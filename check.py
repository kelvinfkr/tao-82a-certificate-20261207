"""Ball-arithmetic upper certificates for the Tao 82a Doche construction."""

import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path

from flint import acb, arb, ctx, fmpq, fmpz_poly

T = fmpz_poly([0, 1, -1])
PUBLIC_CEILING = Fraction("0.2518728823720683")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def positive_integer(value):
    return type(value) is int and value > 0


def rational(value):
    return arb(fmpq(value.numerator, value.denominator))


def load_factors(certificate):
    degree = certificate["D"]
    exponent_denominator = certificate["q_den"]
    require(positive_integer(degree) and positive_integer(exponent_denominator),
            "D and q_den must be positive integers")
    require(certificate["schema"] == "ZZ82A_DOCHE_V1"
            and certificate["T"] == "w = z(1-z)", "unexpected transform")
    groups = []
    for kind, key in (("denominators", "mult"), ("numerators", "q_num")):
        group = []
        for entry in certificate[kind]:
            coeffs = entry["coeffs_desc"]
            require(len(coeffs) >= 2 and all(type(c) is int for c in coeffs)
                    and coeffs[0] != 0, "invalid nonconstant integer factor")
            require(positive_integer(entry[key]), "invalid factor exponent")
            group.append((fmpz_poly(coeffs[::-1]), entry[key]))
        require(group, "empty factor list")
        groups.append(group)
    denominators, numerators = groups
    require(all(poly.leading_coefficient() == 1 for poly, _ in denominators),
            "each denominator must be monic")
    require(sum(poly.degree() * power for poly, power in denominators) == degree,
            "incorrect normalized denominator degree")
    require(sum(poly.degree() * power for poly, power in numerators)
            < degree * exponent_denominator, "numerator degree is not strictly smaller")
    require(all(num.gcd(den).degree() == 0
                for num, _ in numerators for den, _ in denominators),
            "numerator and denominator share a factor")
    return [(p, Fraction(-m, degree)) for p, m in denominators] + [
        (p, Fraction(q, exponent_denominator * degree)) for p, q in numerators
    ]


def prepare(certificate):
    constant, mahler = arb(0), arb(0)
    roots = []
    for polynomial, weight in load_factors(certificate):
        isolated = polynomial.complex_roots()
        require(sum(m for _, m in isolated) == polynomial.degree(),
                "root isolations do not cover the polynomial")
        constant += rational(weight) * arb(abs(polynomial.leading_coefficient())).log()
        for root, multiplicity in isolated:
            coefficient = rational(multiplicity * weight)
            roots.append((root, coefficient, weight > 0))
        if weight < 0:
            composed = polynomial(T)
            composed_roots = composed.complex_roots()
            require(sum(m for _, m in composed_roots) == composed.degree(),
                    "root isolations do not cover the composed denominator")
            for root, multiplicity in composed_roots:
                radius = abs(root)
                upper_log = radius.log().upper() if radius.upper() > 1 else arb(0)
                mahler -= rational(multiplicity * weight) * upper_log
    return roots, constant, mahler


def positive_affine_mean(left, right):
    low, high = sorted((left, right))
    if high <= 0:
        return arb(0)
    if low >= 0:
        return (low + high) / 2
    return high * high / (2 * (high - low))


def panel(roots, constant, centre, radius):
    z = acb(centre.cos(), centre.sin())
    dz = acb(-z.imag, z.real)
    w = z * (1 - z)
    dw = dz * (1 - 2 * z)
    reach = 3 * radius
    crude = mid = constant
    derivative = curvature = arb(0)
    smooth = True
    for root, coeff, numerator in roots:
        offset = w - root
        distance = abs(offset)
        closest = (distance - reach).lower()
        if closest <= 0 and not numerator:
            return None
        if numerator:
            crude += coeff * (distance + reach).upper().log()
        else:
            crude += coeff * closest.log()
        if closest <= 0:
            smooth = False
        if smooth:
            mid += coeff * distance.log()
            derivative += coeff * (dw / offset).real
            curvature += abs(coeff) * (5 / closest + 9 / (closest * closest))
    if crude.upper() <= 0:
        return arb(0), arb(0)
    if not smooth:
        return arb(0), crude.upper()

    # For w = exp(it) - exp(2it), |w'| <= 3 and |w''| <= 5.
    # Taylor's remainder on the entire panel is at most K * radius^2 / 2.
    remainder = curvature * radius * radius / 2
    left, right = mid - derivative * radius, mid + derivative * radius
    low = positive_affine_mean((left - remainder).lower(), (right - remainder).lower())
    high = positive_affine_mean((left + remainder).upper(), (right + remainder).upper())
    return low.lower(), min(high.upper(), crude.upper())


def integrate(roots, constant, start, stop, cells, tolerance, max_depth):
    pi = arb.pi()
    stack = [(0, index) for index in reversed(range(start, stop))]
    lower, upper, closed, evaluated = arb(0), arb(0), 0, 0
    while stack:
        depth, index = stack.pop()
        width = cells << depth
        radius = pi / (2 * width)
        bound = panel(roots, constant, radius * (2 * index + 1), radius)
        evaluated += 1
        if bound is not None and bound[1] - bound[0] <= tolerance:
            lower += bound[0] / width
            upper += bound[1] / width
            closed += 1
        else:
            require(depth < max_depth, f"unclosed interval at {index}/{width}")
            stack.extend(((depth + 1, 2 * index + 1), (depth + 1, 2 * index)))
    return lower, upper, closed, evaluated


def check(path, *, start, stop, cells, tolerance, precision, max_depth):
    require(0 <= start < stop <= cells and tolerance > 0 and precision >= 96
            and max_depth >= 0, "invalid partition or arithmetic settings")
    ctx.prec = precision
    data = path.read_bytes()
    roots, constant, mahler = prepare(json.loads(data))
    lower, upper, leaves, evaluations = integrate(
        roots, constant, start, stop, cells, rational(tolerance), max_depth)
    return {
        "data_sha256": hashlib.sha256(data).hexdigest(),
        "cells": cells, "start": start, "stop": stop,
        "precision": precision, "tolerance": str(tolerance),
        "mahler_upper": str(mahler.upper()),
        "integral_lower": str(lower.lower()), "integral_upper": str(upper.upper()),
        "sum_upper": str((mahler + upper).upper()),
        "evaluations": evaluations, "leaves": leaves,
        "below_public_ceiling": bool(start == 0 and stop == cells and
                                     mahler + upper < rational(PUBLIC_CEILING)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path)
    parser.add_argument("--cells", type=int, default=4096)
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--stop", type=int)
    parser.add_argument("--tolerance", type=Fraction, default=Fraction("1e-7"))
    parser.add_argument("--precision", type=int, default=128)
    parser.add_argument("--max-depth", type=int, default=32)
    args = parser.parse_args()
    try:
        print(json.dumps(check(args.certificate, start=args.start,
                               stop=args.cells if args.stop is None else args.stop,
                               cells=args.cells, tolerance=args.tolerance,
                               precision=args.precision, max_depth=args.max_depth)))
    except (ArithmeticError, KeyError, OSError, TypeError, ValueError) as exc:
        parser.exit(2, f"Certificate replay failed: {exc}\n")


if __name__ == "__main__":
    main()
