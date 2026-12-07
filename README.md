# Tao 82a · a tighter enclosure of LaVerdi's Doche witness

The unchanged public Doche witness has value in
`[0.2518728178501480994674322, 0.2518728178501481000858446]` by an independent Arb calculation. Thus `C_82a < 0.2518728179`. The improvement over the previously reported ceiling `0.2518728823720683` is exactly `0.0000000644720683`. This recomputes the integral on LaVerdi's original factors and exponents. [Original witness and verifier](https://github.com/alexanderlvdi/verified-results/tree/fbfaaf3b7cd3bfb419db6e7885b531a00d528b8b/26-zhang-zagier-c82) · [Doche](https://doi.org/10.5802/jtnb.307)

The exact hypotheses use integer-polynomial checks and rational weights. The two evaluators enclose Mahler measure by certified complex root isolation and bound the integral of the positive part of the normalized logarithmic ratio over the full angular interval. The stricter `0.2518728178` lies below this witness's enclosed value. The lower end of the witness interval does not assert a lower bound on the Tao constant.

Install python-flint and obtain the pinned input before running:

```sh
mkdir -p inputs
curl -fsSL https://raw.githubusercontent.com/alexanderlvdi/verified-results/fbfaaf3b7cd3bfb419db6e7885b531a00d528b8b/26-zhang-zagier-c82/certificate.json -o inputs/public-certificate.json
printf 'e612bc5132f90ce29ffa6061b8303c38749be0d9cb060290414a72f28c1f4998  inputs/public-certificate.json\n' | shasum -a 256 -c
python independent_replay.py --tiles 128 --workers 8
python check.py inputs/public-certificate.json --tolerance 1e-8
```

Prepared with OpenAI Codex assistance for the arithmetic and independent recomputation. Credit for the witness belongs to Alexander LaVerdi.
