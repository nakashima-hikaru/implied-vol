# B17Final: verified finite precision and proof scope

This is a machine-checked certificate for **concrete binary64 outputs** of the
direct A/B chart, not an end-to-end proof for every quote. The checker reads
the represented inputs and the candidate's actual output bits from the Rust
build under test. It does not use the previously computed root, its error
estimate, or any of the volfi coefficients. It does not certify normalized
quote conversion, the Experimental fallback, the platform's libm, or a
different executable. Nothing changes the default solver.

## Root existence, uniqueness, and the test

Fix exact input values `h >= 0` and `b > 0`. For total volatility `s > 0`
define the normalized OTM Black price and its Vega by

```text
d+ = -h/s + s/2,       d- = -h/s - s/2
B(h,s) = exp(-h/2) Phi(d+) - exp(h/2) Phi(d-)
V(h,s) = exp(-h^2/(2s^2) - s^2/8) / sqrt(2*pi)
```

Here `Phi` is the standard normal CDF and `phi = Phi'`. Expanding
`d+^2` and `d-^2` gives
`exp(-h/2) phi(d+) = exp(h/2) phi(d-) = V(h,s)`. As
`d+' - d-' = 1`, differentiation gives
`dB/ds = V(h,s) > 0` everywhere on the positive real line. Thus two
strict signs, `B(h,L) < b < B(h,U)` with `0 < L < U`, prove by continuity
that the unique real root `s*` lies strictly between `L` and `U`.

Algebraically, the PR's attainable-error metric is

```text
rho_J = abs(s_hat - s*) / (2^-52 * (s* + b/V(h,s*)))
```

The verifier decodes the binary64 values as exact dyadics and proves
the bracket signs with [FLINT Arb's enclosing ball arithmetic](https://flintlib.org/doc/guide/types/ball-arithmetic.html),
using `Phi(z) = erfc(-z/sqrt(2))/2`. The Rust output is only a search
hint for the bracket; opposite signs must be established independently.
Each bisection step replaces an endpoint only when the whole residual
ball is on the required side of zero. The checker evaluates the metric
with the **entire** bracket as the root and an enclosing ball for Vega.
It accepts only if the resulting upper endpoint is below 1; a lower
endpoint at least 1 proves a counterexample. Overlap, invalid values,
unproven signs or missing data fail closed. No nominal floating-point
threshold or agreement between precision levels is used as evidence.

The same monotonicity argument gives a continuous-cell **sufficient
condition**, but not a cover of the chart. Given an input cell `H x P`
and positive common brackets, uniform signs
`sup B(H,L) < inf P` and `inf B(H,U) > sup P` imply that
all exact roots are in `S = [L,U]`. If `T` encloses all rounded chart
outputs on that cell, it suffices to establish

```text
sup abs(T-S) < inf (2^-52 * (S + P / V(H,S)))
```

with a positive denominator. This checks the composed Black residual
rather than separately assuming a B17 tail model, but obtaining tight
uniform output enclosures (including libm and branch decisions) is a
separate obligation. The code in this PR does not claim that cover.

## Reproduction

Run on a Rust toolchain supported by this repository. The dependencies
are only for the verification environment:

```sh
python3 -m pip install python-flint==0.8.0 mpmath==1.3.0
RUSTFLAGS='-C target-cpu=native -C target-feature=+fma' \
  bash scripts/run_volfi_b17_certificate.sh
RUSTFLAGS='-C target-cpu=native -C target-feature=+fma' \
  VOLFI_PROOF_FEATURES=volfi_book,fma bash scripts/run_volfi_b17_certificate.sh
```

The first corpus runs the actual B17Final Rust chart on the 495 archived
seam inputs entering the direct chart. The second regenerates the 832
independent chart input pairs but does not compute or consume their
historical mpmath roots. Checker unit tests exercise exact
dyadic decoding, an independently bracketed ATM example, a deliberately
bad output, the retained counterexample, and invalid or unbracketed data.

For the verified Linux x86-64 build, conservative upper bounds were
`0.905020` on the 495 archived inputs and `0.807094` on the 832 generated
ones. These bounds apply only to the emitted binary64 rows.

## Whole-chart claim: disproved on the tested build

A pre-seeded, separate scan of 16,000 exact binary64 input pairs found
**10 proved violations**, with no inconclusive rows. All ten were in
region A (no region-B violations were observed in this scan; that does
not establish a region-B bound). Adjusting only the B-series tail
cannot fix these A-chart witnesses. Some occur away from the upper
chart edge, so a seam-only guard is not sufficient either.

On Linux x86-64 with rustc 1.101.0-nightly (d080e7dff, 2026-09-27),
glibc 2.41 and the flags above, the largest observed violation had

```text
h bits        3f705187b2c77b94
b bits        3fc97ca9a5e6fb7e
output bits   3fe04e386be0362d
1.0868888 < rho_J < 1.0868889
```

The third value is an observed Rust result, not an input to the solver.
The verifier's unit test independently proves the stated interval for
that fixed triple. To replay the chart at the two inputs, or regenerate
all 16,000 pairs:

```sh
printf '%s\n' '3f705187b2c77b94 3fc97ca9a5e6fb7e' > /tmp/volfi-witness.tsv
# For the full scan instead:
# python3 scripts/volfi_book_stress.py --challenge-prices --output /tmp/volfi-witness.tsv
RUSTFLAGS='-C target-cpu=native -C target-feature=+fma' cargo run --locked \
  --release --features volfi_book --example volfi_book_stress -- --proof-tsv \
  < /tmp/volfi-witness.tsv > /tmp/volfi-output.tsv
python3 scripts/verify_volfi_b17.py /tmp/volfi-output.tsv --expect 1
# Use --expect 16000 for the full scan.
```

Exit 1 accompanied by `COUNTEREXAMPLE` is expected on the documented
build. A different build may emit a different last bit; certify its
actual output separately. A production guarantee would require changing
the algorithm or certifying and routing only an explicitly covered
subset; the chart and fallback are not changed in this PR.
