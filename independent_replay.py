#!/usr/bin/env python3
"""Independent Arb audit of the fixed Tao 82a Doche witness."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import gcd
from pathlib import Path
import sys

import flint
from flint import acb, acb_poly, arb, ctx, fmpq, fmpz_poly

CERTIFICATE = Path(__file__).resolve().parent / 'inputs/public-certificate.json'
DIGEST = 'e612bc5132f90ce29ffa6061b8303c38749be0d9cb060290414a72f28c1f4998'
BITS = 256
PLACES = 25
SCALE = 10**PLACES
GREEN = Fraction('0.2518728181')
LOCAL = Fraction('0.251872818058')
SHARPER = Fraction('0.2518728179')
RED = Fraction('0.2518728178')
PUBLIC = Fraction('0.2518728823720683')
DISPLAY = Fraction('0.2518729')


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def exact_arb(value):
    return arb(fmpq(value.numerator, value.denominator))


def endpoints(value):
    require(value.is_finite(), 'nonfinite interval')
    scaled = value * SCALE
    return (int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz()))


def decimal(value):
    sign = '-' if value < 0 else ''
    whole, fraction = divmod(abs(value), SCALE)
    return f'{sign}{whole}.{fraction:0{PLACES}d}'


def finite_decimal(value):
    scaled = value * SCALE
    require(scaled.denominator == 1, 'insufficient decimal places')
    return decimal(scaled.numerator)


def load_certificate():
    def no_duplicates(pairs):
        entry = dict(pairs)
        require(len(entry) == len(pairs), 'duplicate JSON key')
        return entry

    data = CERTIFICATE.read_bytes()
    require(sha256(data).hexdigest() == DIGEST, 'unexpected witness bytes')
    doc = json.loads(data, object_pairs_hook=no_duplicates)
    require(set(doc) == {'schema', 'T', 'D', 'q_den', 'denominators', 'numerators'}, 'schema keys')
    require(doc['schema'] == 'ZZ82A_DOCHE_V1' and doc['T'] == 'w = z(1-z)', 'schema or map')
    require(all(type(doc[k]) is int and doc[k] > 0 for k in ('D', 'q_den')), 'scale')
    names = set()
    groups = []
    for key, weight, monic in [('denominators', 'mult', True), ('numerators', 'q_num', False)]:
        group = []
        for row in doc[key]:
            require(set(row) == {'name', 'coeffs_desc', weight}, 'factor keys')
            name, coeffs, multiplicity = row['name'], row['coeffs_desc'], row[weight]
            require(isinstance(name, str) and name and name not in names, 'factor name')
            names.add(name)
            require(len(coeffs) >= 2 and all(type(c) is int for c in coeffs), 'coefficients')
            require(coeffs[0] > 0 and gcd(*coeffs) == 1, 'factor leading coefficient or content')
            require(not monic or coeffs[0] == 1, 'nonmonic denominator')
            require(type(multiplicity) is int and multiplicity > 0, 'nonpositive exponent')
            group.append((fmpz_poly(coeffs[::-1]), multiplicity))
        groups.append(group)
    denominators, numerators = groups
    require((len(denominators), len(numerators)) == (5, 20), 'factor counts')
    require(all(p.degree() == 112 for p, _ in denominators), 'denominator degrees')
    d = sum(p.degree() * m for p, m in denominators)
    require(d == doc['D'], 'denominator total degree')
    n = d * doc['q_den']
    a_degree = sum(p.degree() * m for p, m in numerators)
    require(0 < a_degree < n, 'numerator degree')
    for (p, _), (q, _) in product(denominators, numerators):
        require(p.gcd(q).is_one(), 'common factor between numerator and denominator')
    return n, doc['q_den'], denominators, numerators, a_degree


def mahler_part(denominators, denominator_degree):
    total = arb(0)
    root_counts = []
    for polynomial, multiplicity in denominators:
        roots = polynomial.complex_roots()
        count = sum(order for _, order in roots)
        require(count == polynomial.degree(), 'incomplete root isolation')
        root_counts.append(count)
        measure = arb(0)
        for root, order in roots:
            disc = 1 - 4 * root
            if disc.imag.is_zero() and disc.real < 0:
                radical = acb(0, (-disc.real).sqrt())
            else:
                require(disc.imag.is_zero() or not disc.imag.contains(0), 'unresolved real root')
                if disc.is_zero():
                    radical = acb(0)
                else:
                    radical = disc.sqrt(analytic=True)
            require(radical.is_finite(), 'undetermined inverse image')
            for z in ((1 + radical) / 2, (1 - radical) / 2):
                measure += order * abs(z).max(1).log()
        total += multiplicity * measure
    return endpoints(total / denominator_degree), root_counts


def check_denominator_circle(denominators):
    z = fmpz_poly([0, 1])
    for polynomial, _ in denominators:
        lifted = polynomial(z * (1 - z))
        reciprocal = fmpz_poly(lifted.coeffs()[::-1])
        require(lifted.gcd(reciprocal).is_one(), 'denominator circle exclusion failed')
    return len(denominators)


class Panel:
    def __init__(self, factors, center):
        self.pi = arb.pi()
        z = acb(exact_arb(center)).exp_pi_i()
        self.anchor = (z * (1 - z)).mid()
        shift = acb_poly([self.anchor, 1])
        self.factors = []
        for polynomial, weight in factors:
            local = acb_poly(polynomial)(shift)
            self.factors.append((local, local.derivative(), weight))

    def shifted_argument(self, t):
        z = t.exp_pi_i()
        return z * (1 - z) - self.anchor, z

    def point_range(self, left, right):
        t = exact_arb(left).union(exact_arb(right))
        w, z = self.shifted_argument(acb(t))
        lo, hi = arb(0), arb(0)
        values = []
        for polynomial, derivative, weight in self.factors:
            value = polynomial(w)
            values.append((value, derivative, weight))
            lower, upper = value.abs_lower(), value.abs_upper()
            if not upper > 0:
                return None, None
            if weight > 0:
                hi = None if hi is None else hi + weight * upper.log()
                lo = None if lo is None or not lower > 0 else lo + weight * lower.log()
            else:
                hi = None if hi is None or not lower > 0 else hi + weight * lower.log()
                lo = None if lo is None else lo + weight * upper.log()
        if ((hi is not None and hi <= 0) or (lo is not None and lo >= 0)
                or lo is None or hi is None):
            return lo, hi

        # Independent centered enclosure, using d/dt log|P(w)| = Re(P'(w)w'/P(w)).
        # If rectangular division fails, the direct magnitude enclosure still applies.
        w_derivative = acb(0, self.pi) * z * (1 - 2 * z)
        slope = sum((weight * (derivative(w) * w_derivative / value).real
                     for value, derivative, weight in values), arb(0))
        if slope.is_finite():
            midpoint = (left + right) / 2
            point, _ = self.shifted_argument(acb(exact_arb(midpoint)))
            center = sum((weight * abs(polynomial(point)).log()
                          for polynomial, _, weight in self.factors), arb(0))
            delta = exact_arb((right - left) / 2)
            centered = center + slope * (-delta).union(delta)
            if centered.is_finite():
                lo = lo.lower().max(centered.lower())
                hi = hi.upper().min(centered.upper())
        return lo, hi

    def analytic_integrand(self, t, analytic):
        w, _ = self.shifted_argument(t)
        conjugate_w, _ = self.shifted_argument(t.conjugate())
        # The second factor continues the complex conjugate on the real axis.
        # Arb verifies the principal log's branch domain on complex boxes.
        total = acb(0)
        for polynomial, _, weight in self.factors:
            square = polynomial(w) * polynomial(conjugate_w).conjugate()
            value = square.log(analytic=analytic)
            if not value.is_finite():
                return acb('nan')
            total += weight * value
        return total / 2

    def integrate_positive(self, left, right):
        a, b = exact_arb(left), exact_arb(right)
        require(a.is_exact() and b.is_exact(), 'quadrature endpoints must be exact dyadics')
        result = acb.integral(self.analytic_integrand, a, b, abs_tol=arb(2)**-72,
                              rel_tol=arb(2)**-72).real
        require(result.is_finite() and result.rad() < arb(2)**-60,
                f'quadrature did not meet the enclosure goal on {left}..{right}')
        return result

    def integrate(self, left, right):
        accepted = []
        counts = Counter()
        pending = [(left, right)]
        while pending:
            a, b = pending.pop()
            lo, hi = self.point_range(a, b)
            counts['tested'] += 1
            if hi is not None and hi <= 0:
                accepted.append((a, b, 'nonpositive', arb(0)))
            elif lo is not None and lo >= 0:
                accepted.append((a, b, 'positive', None))
            elif hi is not None and (cap := exact_arb(b - a) * hi) < arb(2)**-67:
                accepted.append((a, b, 'unresolved_sign', arb(0).union(cap.upper())))
            else:
                require(b - a > Fraction(1, 2**55), f'could not bound panel {a}..{b}')
                m = (a + b) / 2
                pending.extend([(m, b), (a, m)])

        cursor = left
        merged = []
        for a, b, kind, value in accepted:
            require(a == cursor and a < b, 'gap or overlap among accepted panels')
            counts[kind] += 1
            cursor = b
            if merged and kind == 'positive' and merged[-1][2] == 'positive':
                start, _, _, _ = merged[-1]
                merged[-1] = (start, b, kind, None)
            else:
                merged.append((a, b, kind, value))
        require(cursor == right, 'incomplete accepted panel coverage')
        total = arb(0)
        for a, b, kind, value in merged:
            if kind == 'positive':
                value = self.integrate_positive(a, b)
                counts['quadratures'] += 1
            total += value
        return endpoints(total), dict(counts)


def run_tile(job):
    index, count = job
    ctx.prec = BITS
    n, scale, denominators, numerators, _ = load_certificate()
    factors = [(p, arb(fmpq(m, n))) for p, m in numerators]
    factors.extend((p, -arb(fmpq(m * scale, n))) for p, m in denominators)
    left, right = Fraction(index, count), Fraction(index + 1, count)
    interval, stats = Panel(factors, (left + right) / 2).integrate(left, right)
    return {'index': index, 'left': str(left), 'right': str(right),
            'bounds': [decimal(x) for x in interval], 'panels': stats}


def run(args):
    ctx.prec = BITS
    require(args.tiles > 0 and args.tiles & (args.tiles - 1) == 0, 'tile count must be a power of two')
    require(args.workers > 0, 'workers must be positive')
    start, stop = args.range or (0, args.tiles)
    require(0 <= start < stop <= args.tiles, 'invalid tile range')
    n, scale, denominators, _, a_degree = load_certificate()
    circle_checks = check_denominator_circle(denominators)
    jobs = [(i, args.tiles) for i in range(start, stop)]
    if args.workers == 1:
        tiles = list(map(run_tile, jobs))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            tiles = list(pool.map(run_tile, jobs))
    cursor = Fraction(start, args.tiles)
    lower, upper = Fraction(), Fraction()
    stats = Counter()
    for index, tile in zip(range(start, stop), tiles, strict=True):
        require(tile['index'] == index and Fraction(tile['left']) == cursor, 'tile coverage start')
        cursor = Fraction(tile['right'])
        require(cursor == Fraction(index + 1, args.tiles), 'tile coverage end')
        lo, hi = map(Fraction, tile['bounds'])
        require(lo <= hi, 'reversed interval')
        lower += lo
        upper += hi
        stats.update(tile['panels'])
    receipt = {'certificate_sha256': DIGEST, 'python': sys.version, 'python_flint': flint.__version__,
               'flint': flint.__FLINT_VERSION__, 'precision_bits': BITS, 'tiles': args.tiles,
               'active_range': [start, stop], 'panel_totals': dict(stats), 'tile_receipts': tiles,
               'integral': [finite_decimal(lower), finite_decimal(upper)],
               'degree_A_in_w': a_degree, 'degree_B_in_w': n, 'D': n // scale, 'q_den': scale,
               'degree_gap_in_w': n - a_degree, 'cross_gcd_checks': 100,
               'denominator_reciprocal_gcd_checks': circle_checks}
    if start == 0 and stop == args.tiles:
        base, counts = mahler_part(denominators, n // scale)
        low_total = lower + Fraction(base[0], SCALE)
        high_total = upper + Fraction(base[1], SCALE)
        receipt.update({'mahler_root_counts': counts, 'mahler_part': [decimal(x) for x in base],
                        'witness_value': [finite_decimal(low_total), finite_decimal(high_total)],
                        'strict_target': finite_decimal(GREEN), 'local_endpoint': finite_decimal(LOCAL),
                        'sharper_passing_threshold': finite_decimal(SHARPER),
                        'stronger_failing_threshold': finite_decimal(RED),
                        'strict_target_pass': high_total < GREEN, 'local_endpoint_pass': high_total < LOCAL,
                        'sharper_threshold_pass': high_total < SHARPER,
                        'stronger_threshold_fails_for_witness': low_total > RED,
                        'target_minimum_slack': finite_decimal(GREEN - high_total),
                        'local_endpoint_minimum_slack': finite_decimal(LOCAL - high_total),
                        'sharper_threshold_minimum_slack': finite_decimal(SHARPER - high_total),
                        'stronger_threshold_minimum_shortfall': finite_decimal(low_total - RED),
                        'public_exact_minus_target': finite_decimal(PUBLIC - GREEN),
                        'public_display_minus_target': finite_decimal(DISPLAY - GREEN),
                        'public_exact_minus_witness_upper': finite_decimal(PUBLIC - high_total),
                        'public_display_minus_witness_upper': finite_decimal(DISPLAY - high_total)})
    print(json.dumps(receipt, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tiles', type=int, default=128)
    parser.add_argument('--workers', type=int, default=8)
    parser.add_argument('--range', nargs=2, type=int, metavar=('START', 'STOP'),
                        help='diagnostic partial run, never emits a full verdict')
    run(parser.parse_args())
