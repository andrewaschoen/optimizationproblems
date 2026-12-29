# An upper bound for the tight knot constant and a gap for average crossings

**29 December 2026 · Candidate entry for [22a](https://teorth.github.io/optimizationproblems/constants/22a.html) · Unrefereed**

The proposed strict upper bound is **8.568830824320** in the unit tube-radius convention. Along the sequence of constructed embeddings, the limiting ratio of average crossing number to minimum diagram crossing number is at least **1.223440**. The first statement can be checked without the second. Neither determines the exact constant or attainment. The [research note](22a.pdf) and [TeX source](22a.tex) give the proofs, prior work and scope of each computation.

## Replay

From the directory containing this file use Python 3.10 or later. Verification needs no third-party dependencies, network access or floating-point optimization. The calculations are single-process. To check the included files on macOS, run `shasum -a 256 -c SHA256SUMS`. On Linux use `sha256sum -c SHA256SUMS`.

~~~sh
python3 -I -B -S -O verify_c22a_v1.py upper.json
python3 -I -B -S -O cosine.py
python3 -I -B -S -O flux.py upper.json
~~~

1. **Main certificate.** Pinho’s unmodified V1 checker should certify the strict comparison against `8568830824320 / 1000000000000` and reject 10 of 10 negative controls. It certifies positivity of F, Phi and E on 4, 16 and 44 terminal boxes, and excludes joint zeros on 11 boxes. The final output's historical “previous” field refers to Tiruviluamala's bound. The comparison against Pinho’s published 8.56883928 follows directly.
2. **Separate integral check.** A fresh cosine interpolation calculation using interval arithmetic should enclose 10²² times the normalized volume between 8337011330671592420899 and 8337011330671592420900. For the normalized helicity minorant the endpoints are 1500475137944686631410 and 1500475137944686631411. This checks the fourth-power comparison using different arithmetic and the same analytic formulas. It does not check the field hypotheses.
3. **Crossing excess.** Run after the first check. This reuses V1 polynomial primitives. The 32 by 20 cell calculation with 80 angular arcs should print the upper numerator 15019049873198 for helicity divided by pi in units of 10⁻¹⁴, and a fractional gap lower bound with floor 223440 in millionths. It also checks two exact flux identities. The bound 7.36605 applies only to a proposed inequality using average crossings for every thick embedding.

The executable checks address finite inequalities. Gu's single-component realization, the redrawing of a braid, and the limits from discrete knots to integrals remain mathematical arguments for review. The direct upper bound uses only Sections 1 and 2 of the note with a limsup. Sections 3–6 prove the result about average crossings. Section 7 documents the separate moment check. Section 8 gives a uniform gap with a weaker explicit constant.

## Provenance

[Gu’s realization, Section 2](https://github.com/FireflySentinel/optimization-constants-llm-experiment/blob/a94acafd7bdd3b01971a4a340e88b0e388a61f01/tight-knot-constant/PROOF.md) and the [axis-segment parametrization](https://github.com/theslyprofessor/opt-certs-2026-12/tree/2c23ad9e8aaf3cea253842fe8b0950d6d6e2f8d3/C_22a_ub_v4) are the analytic and geometric inputs. The search increases the polynomial degrees and changes all coefficient sets and the comparison target from [Ricardo Pinho's certificate](https://github.com/rpinho/math/tree/98b7a3a4e803a7f08d8430c9cc6601c445ba3327/c22a). The original `verify_c22a_v1.py` and `cert_c22a.json` are included unchanged under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The adapted data are identified separately as `search/start.json` and `upper.json`. The [optional search notes](search/README.md) explain discovery. For a control run on the exact upstream data use

~~~sh
python3 -I -B -S -O verify_c22a_v1.py cert_c22a.json
~~~

Expect the original target 8.56883928 and a computed ceiling of 8.568839266263. Pinho’s alternative Arb checker was not used.

Andrew Adams Schoen directed the research. OpenAI Codex prepared the arguments, coefficient search, code, automated checks and draft. No independent human confirmation or removal of a verification marker is claimed.
