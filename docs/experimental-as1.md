# Experimental: a small residual in the extreme lower tail

This note concerns only the AS1 path of `solver::Experimental`. Hybrid is
unchanged. The goal is to avoid downward jumps in implied volatility when a
tiny positive option price goes up by one binary64 tick. The sweeps below
are finite; the conditional **accuracy** bound is not a monotonicity proof.

## Why center the slope

Let `a=|ln(F/K)|`, `b` be the normalized OTM price, `s` total volatility,
`h=a/s`, `t=s/2`, `y=h²`, `A=a²/4`, `T=A/y`, and
`M(x)=∫₀^∞ exp(−xv−v²/2) dv` the Mills ratio. Write

```text
D  = (M(h-t)-M(h+t))/(2t)
C  = y D
B  = a exp(-(y+T)/2) C / (sqrt(2π) y sqrt(y))
g  = log(B/b)
g' = -1/(2C)                 (derivatives in y)
```

Near the solution the change in `s` for one price tick can be much
smaller than one output ULP. Previously we rounded `D`, then `D/h`, then
its logarithm. Their noise, including a discontinuity when the quadrature
rule changed, could dominate the entire change in the residual.
The new calculation works with `d=C-1` and evaluates the residual **before**
rounding a full price. It neither queries neighboring prices nor clamps
the result against an earlier answer.

For an atom `(z,w)`, put `K=y−T+z`, `q=4Tz/K²` and
`P(q)=atan(sqrt(q))/sqrt(q)≈1+q U(q)`. Then the centered contribution is

```text
w (y P(q)/K - 1) ≈ w (T-z+y q U(q))/K.
```

Accumulate these small terms and a precomputed correction for the weight
sum. Use the existing rounded polynomial without its final addition of one.
Write `a=ma·2^ea`, `b=mb·2^eb` with exact mantissas in `[1/2,1)`, scaling
subnormals by `2^54` first. With `k=ea−eb`, form

```text
X = (k-20) log 2 - (y+T)/2
N = ma 2^20 exp(X)/sqrt(2π)
R = mb y sqrt(y)
z = (N(1+d)-R)/(2R + N(1+d)-R)
g = 2 atanh(z).
```

Combining the low words with the slope correction lets `N.hi−R.hi`
cancel exactly. The resulting small argument needs terms only through
`z^5`. One fourth-order Householder step in `y` suffices. The output
reuses the existing `h`, its square residual, and the division residual
of `a/h`, instead of taking a second square root.

## Conditional error ledger

Run `python3 scripts/verify_as1_tail.py` from a clean checkout. It binds
the live source and checks the following bounds with exact fractions.
As in [Numerics](numerics.md#conditional-precision-bounds), take
`u=2^-53`, round-to-nearest-even, gradual underflow, explicit fused
`mul_add`, correctly rounded square root, no reassociation, and relative
error at most `u` on the two library logarithms used **only by the seed**.
Those log errors are platform assumptions, not guarantees from Rust.
The proof below supplies the analytic identities and elementary
rounding budgets used in the checker; this is not a machine-checked
derivation from Rust semantics.

### Seed

On the accepted branch, `1e-100≤a≤10` (binary64 endpoints), `k≤1077`,
and the computed `L` approximates `2 log(a/(b sqrt(2π)))` to within
`E=2^-36` absolute. For the computed `L∈(70,1500)` let `l=log L` and

```text
p = 9l - 6 - A
c = 13.5l² - (3A+45)l + 5A + 39
y = L - 3l + m,            |m - p/L - c/L²| < E.
```

The first three coefficients of `g` nearly cancel. To retain this
cancellation under interval evaluation put `r=1/y`, `δ=1−y/L`,
`e=C−1+3r`, and `f(x)=−log(1−x)−x`. Substitution gives

```text
g = -3m/(2L) - c/(2L²) + 1.5 f(δ)
    - (A/2+3)rδ + e - f(1-C) + error,    |error| < E.
```

For independent `v∼Gamma(shape=2,rate=1)` and `j∼Uniform[-1,1]`, the
change of variable `v=h·(integration variable)` in the Mills integral
gives `C=E[exp(Φ/y)]`, `Φ=avj/2−v²/2`. Expand only the negative quadratic
exponential through orders five and six, giving pointwise lower and
upper bounds. After integrating each term, its unsigned magnitude is

```text
(2n)! r^n / (2^n n!)  ·  Σ_{k=0}^n binom(2n+1,2k+1) (Ar²)^k
                        / (1−Ar²)^(2n+1).
```

For positive arguments of `f` the series through degree five plus the
geometric tail bounds both occurrences. Adaptive interval subdivision
on `[70,1500]×[0,25]` gives `56<y<1500` and `|g|≤0.0033` in 1,843
boxes. This covers the rounded seed, not merely its algebraic ideal.

### Quadrature and residual

Since `−M'(x)=1−xM(x)`, the slope is an average of this function over
`[h−t,h+t]`. Integrating the rational approximant `Σ w/(x²+z)` over
that interval gives precisely the atan expression above. For a direct
bound on these **stored high words**, use consecutive convergents

```text
x M(x) = 1 / (1 + r / (1 + 2r / (1 + 3r / ...))),  r = 1/x².
```

Indeed `I_n=∫₀^∞ v^n exp(−xv−v²/2)dv>0` satisfies
`I_1=1−xI_0`, `I_{n+1}=nI_{n−1}−xI_n`; each nested reciprocal reverses
the order. Depths 24 and 25 bracket the true function. Subtract
`(1−xM)/r` from `Σw/(1+rz)` by cross-multiplication, bounding the
numerator by Bernstein coefficients and the positive denominator by its
constant-at-the-left-end value in each of 16 intervals. The rule
intervals cover `[7,14]`, `[12,22]`, `[20,41]` with lower endpoints
padded by `1e−11` for the rounded guards. Multiply by `y/x²` and charge
`|1+correction−Σw|` explicitly: the combined absolute error is below `2u`.

* In forming `q`, the relative errors in `T,K,1/K,q` are at most
  `4u,3u,5u,18u`. The [atan checker](../scripts/verify_as1_atan.py)
  bounds the rounded coefficients and four tail FMAs; `|P'|≤1/3` follows
  from `P(q)=∫₀¹ 1/(1+qv²)dv`. The weighted sum of absolute centered
  terms is below 0.06. In addition to the errors in `T` and `q`, charge
  `15u·0.06` for the rounded subtractions, shifted FMAs, weights and
  additions. Thus `d` is within `4u` absolute of `C−1`.
* For `y≥55`, the integral gives `1−3/y≤C≤1/(1−A/y²)` by dropping the
  positive cosh correction for the lower bound and the Gaussian damping
  for the upper. Eliminating `k` with the expression for `g` yields
  `−9<X<−1`; the subtraction `sh−y/2` is exact by Sterbenz.
  The split log-two product has error below `10,000u²` absolute
  (`|k−20|≤1077`); the corrected `T` error is below `32u²`.
  FastTwoSum supplies the residual of subtracting `T.hi/2`. Combining
  low words costs less than `10^5 u²` in total. For the rounded root
  `h=sqrt(y)(1+ε)`, `y h−h(h²−y)/2=y sqrt(y)(1−1.5ε²−0.5ε³)`.
  Two product residuals and their low-word FMAs therefore bound the
  relative error in `R` by the same conservative budget.
* The existing [Gaussian factor](experimental-finish-transfer.md#current-gaussian-factor)
  has relative error below `u/16`. Moving a power of two onto the
  mantissa is exact here; the unnormalized low word is below 0.006 of
  the high word. In `rawmul` one operand is a scalar: separately rounding
  the low product and low sum costs less than `0.013u` relative.
  In units of `R`, allow `0.1u` for the two small low-word operations,
  shifted FMA and final difference, plus `0.02u` for these extra
  Gaussian-product and exponent errors. With `N/R<1.07`, the residual
  error is below `5u R`. Propagating through the division and adding
  `2|z|^7/(7(1−z²))` for the omitted atanh tail gives `|Δg|<7u`.

### One-step inverse

On the whole `y≥55` interval, `0.49≤|g'|≤0.54`. For derivatives of
`C` use `Φ≤25/2` and
`E[|Φ|^j exp(Φ/y)]≤1.3 E[(5v+v²/2)^j]`; all required Gamma moments
are factorials. Differentiating the log-price formula bounds
`|g''/g'|<0.003`, `|g'''/g'|<0.00015`, `|g⁽⁴⁾|<4·10^-6`.

Let `p=g'`, `l=−1/2+(T−3)/(2y)`. Since `l=B''/B'`,
`2c=g''/p=l−p`, `6d=g'''/p=l'+(l−p)(l−2p)`. With `n=2Cg` the
update `s₁=n(1+cn)/(1+2cn+dn²)` satisfies the exact identity

```text
s₁+c s₁²+d s₁³−n = c(s₁−n)² + d s₁(s₁²−n²).
```

The slope and log errors give `|Δn|<15u`. In these bounded formulas
`|Δp|<4u`, `|Δl|<2u`, `|Δl'|<u`; allowing `20u` absolute in
each of `c,d` and `10u` relative in the rational update covers the
rounding, including the two near-one denominators. The step is below
0.007 in magnitude. Apply the identity to the rounded coefficients and
Taylor's theorem with the fourth derivative above. Both the corrected
point and the true root stay in `y≥55`; the derivative lower bound
gives absolute error below `35u` in the corrected squared argument.

Finally use `w=(s₁−(h²−y))/y`, with the square residual from FMA.
Replacing `h²` by `y` in this denominator costs less than `3u`
relative; `|w|<0.00013`. The binomial through degree four for
`(1+w)^(-1/2)` has tail at most `|w|^5/(1−|w|)`. The rounded polynomial,
product and correction cost less than `30u|w|+30u²` before final
rounding, since all polynomial coefficients have magnitude ≤1 and
the compensated quotient low word is at most `2u` relative. Together
this yields conditional relative error below `(2/3)·2u`, hence
`rho_J<2/3` on accepted normalized AS1 inputs. This bound does not
transfer to a rounded market coordinate or to another route.

## Reproduction and measurements

From the candidate checkout, with `mpmath` for the stress audit:

```sh
git worktree add --detach ../iv-before-as1 3ea3789
cargo test --locked --release --features experimental --test experimental_as1
python3 scripts/verify_as1_tail.py
python3 scripts/stress_experimental_as1.py --base ../iv-before-as1 --roots
```

Each comparison is between two positive adjacent binary64 **prices** using
the public builders. The first two groups use nine-quote windows; the last
three bisect the rounded gates and test 67 quotes around each crossing.
Counts include repeats, and do not estimate incidence in real trades.

| Population | Pairs | Previous declines | New declines |
|---|---:|---:|---:|
| Broad, both APIs | 12,480,000 | 40 | 0 |
| Lower tails including dyadic and subnormal quotes, both APIs | 10,549,416 | 957 | 0 |
| AS1 admission | 27,720,000 | 2,583 | 0 |
| Rule at 12 | 27,720,000 | 2,911 | 0 |
| Rule at 20 | 27,720,000 | 2,198 | 0 |

We verified the mathematical order independently on both sides of
**every** previous reversal, using a multiprecision sign bracket on the
original erfc equation. Maximum error on the affected normalized quotes
fell from 0.599435 to 0.503034 ULP. On the 138 affected market quotes,
the maximum was unchanged at 1.042461 ULP; their mean rose from 0.506095
to 0.519768 ULP. Eliminating the price reversal need not improve the
nearest rounding of both endpoints. The ordinary mixed market control
(512 quotes) was bit-identical, with mean/p99/max 0.283219/0.912270/1.278535 ULP.

Same-host Linux x86-64 EPYC 9V74, rustc 1.100.1, identical locked bench
profile on both checkouts. Generic used no target flags; native used
`-C target-cpu=native -C target-feature=+fma`. Build with
`cargo bench --locked --features experimental --bench implied_black_vol_paths --no-run`.
For each row run the executable pinned to one CPU with
`393216 3 --solver experimental --as1-paths --case as1_mixed` (or
`--experimental-paths --case mixed_full` etc.). Alternate ABBA/BAAB for
16 blocks. Numbers are median ns/call over process medians; changes are
the median of within-block ratios, not the ratio of the displayed medians.

| Case | Generic: before → after | Paired change | Native: before → after | Paired change |
|---|---:|---:|---:|---:|
| AS1 mixed | 126.77 → 86.19 | −31.0% | 123.30 → 80.74 | −35.4% |
| AS1 central | 125.19 → 80.92 | −35.6% | 125.18 → 82.10 | −35.1% |
| AS1 high-a guard | 132.24 → 87.11 | −33.3% | 127.49 → 86.67 | −32.4% |
| AS1 deep tail | 121.80 → 82.31 | −32.7% | 131.35 → 86.03 | −32.7% |
| Mixed full | 166.68 → 157.81 | −3.3% | 143.63 → 142.00 | −0.7% |
| Mixed normalized | 162.21 → 156.24 | −2.1% | 149.12 → 147.88 | −1.0% |

Every AS1 mixed block improved for both builds. Ordinary mixed workloads
were much noisier and include largely unaffected paths. Treat those rows
as regression checks, **not** a claim of a general speedup. The generic
bench text grew by 3,384 bytes (0.43%), native by 80 bytes.
