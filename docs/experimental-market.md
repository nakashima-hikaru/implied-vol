# Experimental: inverting quoted prices before rounding away a boundary

The public call is `ImpliedBlackVolatility::builder()...build()?.calculate_with::<Experimental>()`.
This is an opt-in change. Hybrid, Jaeckel, FlashIv and the default `calculate`
keep their existing price, expiry and solver contracts. The normalized builder
still takes the specified binary64 `(x, beta)`, not the original market quote.

## Why use two sets of coordinates?

For a one-year call with `F=100`, `K=102` and `price=100.0_f64.next_down()`, the old
market adapter returned **16.978148551203606**; the root of the quoted Black
equation rounds to **16.52827470669954**. An accurate inversion of a rounded
normalized quote solves a different problem here. At other scales a strictly
interior quote even rounded onto, or beyond, the cap.

Let `C` be the actual call or put cap, `m=min(F,K)`, `a=abs(log(F/K))`,
`g=C-price` and `v` the out-of-the-money time value. The exact relation is
`g+v=m`. Respect the public rounded intrinsic-price boundary first. For
positive time value:

* If the ITM intrinsic exceeds `m`, use `v=m-g`. Here `price>C/2`, so `g` is
  exact by Sterbenz's lemma. Otherwise the intrinsic subtraction is exact
  (or zero) and we can use `price-intrinsic`. This avoids losing the small
  difference to a rounded intrinsic at the first price tick above it.
* For `a<=10` and `g<=m/4` with normal `m`, pass the exact gap to the upper
  solver. Form `d=g/m` and the low correction `fma(-d,m,g)/m`. For small
  `a` the normal seed uses `d/(1+exp(a))`; otherwise use the fitted
  log-gap seed. Both keep the compensated Mills finish at its full degree:
  accuracy tolerances derived from already-rounded normalized quotes should
  not be spent on the precisely observed gap. Within `16*EPSILON*m` just
  below the switch, cap the lower-side result at the join value. Without
  this last check rounded beta can produce a downward step at the join.
* Ordinary quotes still use the normalized inverse. Divide by `F` at ATM.
  For subnormal `m` and `a<=10`, rescale both prices and the time value by
  `2^54` together before taking square roots. For very small ATM beta use
  `s=sqrt(2*pi)*beta*(1+O(beta^2))` with a `2^600` scale carried through
  annualization; even when total volatility rounds to zero the annualized
  result may be representable.
* For `a>10`, subnormal-unit upper tails and non-ATM quotes whose beta
  would be subnormal or zero, build the log target from the smaller of
  `g,v` and `m`. Subtract compensated logs rather than forming their ratio.
  The log solver reuses the existing safeguarded iteration when in range.
  The normalized route also accepts positive subnormal beta for `a>10`:
  now `a<2148 log(2)<1489` is necessary. Shift beta by 54 bits before
  scaling for cap classification, so the remaining exponent fits a single
  normal power of two.

Above, `s=sigma*sqrt(T)`. Positive expiry, exact cap, invalid prices and
zero time value are tested through both call and put entry points. No
unrepresentably small final result is promised to be positive.

## Deep lower tail

When `L=-log(v/m)>=690` in the market route, set `X=a/s-s/2`,
`Y=sqrt(X^2+2a)` and `s=2a/(X+Y)`. With `M(x)=Phi(-x)/phi(x)`,

```text
v/m = phi(X) [M(X)-M(Y)]
u = 1/X, w = 1/Y
M(X)-M(Y) = s*u*w*P(u,w)
d log(v/m) / dX = -X/P
```

Direct subtraction loses the entire difference when `F` and `K` are
adjacent. Instead, divide the Mills series term by term using
`H_n=(u^(n+1)-w^(n+1))/(u-w)`, evaluated as `H_n=u*H_(n-1)+w^n`.
Through `j=10`, `P` is approximated by the sum of
`(-1)^j (2j-1)!! H_(2j)`, with constant term one.

For the truncation bound, write
`M(1/u)=u integral_0^infty exp(-r) exp(-u^2 r^2/2) dr`. The derivative
of the inner scaled exponential is `(1-2t)exp(-t)`, `t=u^2 r^2/2`.
After degree ten its error is at most
`t^11/11! + 2t*t^10/10!` by Taylor's theorem. Integration and the mean-value
theorem bound the divided-difference truncation error by
`23!!/32^22 < 3e-22` whenever `0<w<=u<=1/32`, even as the points coalesce.

For distinct positive binary64 market inputs `2^-54 <= a < 1455` and
`L < 1455`. At `X=32` we have `Y<63`, `s>2^-60` and `P>=1-3/32^2`
by integrating `(1-2t)exp(-t)>=1-3t`. Thus the loss is below 570 there.
At `X=55` it exceeds 1512 by the normal tail bound. The root lies between
these points. Start Newton at `sqrt(2L)`, require a small residual and
reuse the compensated geometry and cubic finalizer. This is a truncation
and root-location argument, **not** a proof that every rounded iteration
converges in six steps. Failure to meet the residual test returns no result.

## Fewer dependent additions

For finite, nonoverflowing binary64 sums, FastTwoSum after ordering by
magnitude yields the same exact residual as Knuth TwoSum under the
[existing arithmetic assumptions](numerics.md#conditional-precision-bounds).
Adding a residual back to its already rounded high part rounds to that
same part, including ties to even. The `+0.0` in scalar renormalization
preserves the old signed-zero convention. Unit tests compare both parts
against the previous expression, including signed zeros and subnormals.

The Horner kernels avoid a dynamic compare only where the coefficient
dominates the rounded product. `scripts/verify_experimental_fastsum.py`
bounds the absolute Horner recursion on every represented row with exact
fractions, including omitted tail coefficients and rounding both product
and sum. It uses a padded half-cell radius 0.251, `(a/2)^2 <= 0.051`
in sinhc, and the inherited central conversion bounds. Maximum bounds on
the product/coefficient ratios:

| Kernel | Upper bound |
|---|---:|
| Direct D | 0.353 |
| Paired Mills, both indices at least 7 | 0.827 |
| Nonnegative Mills arguments | 0.209 |
| sinhc | 0.009 |
| Final central correction against one | 0.017 |

The preceding Mills row fails the sufficient test; keep the full sum
whenever either index is below 7. The central checker's existing
`result.high().lo > result.l` condition supplies the dominance for
dropping a final redundant renormalization before a scalar result.

The source checks reconstruct the pinned common finish and pre-packing
rank kernel, undo only the enumerated central and D0 edits and rejoin
the unchanged normal-price large iteration. These are not a new global
`rho_J` proof. The archived continuous proof still requires its separate
`implied-black-volatility` tree, unavailable for this run. Neither market
normalization nor general subnormal prices are in that proof's domain.

## Evidence and reproduction

The first comparison is against the version after PR #15, before the
separate runtime-dispatch optimization measured at the end of this note. These are deliberately
adversarial populations, **not** expected market failure frequencies.
`scripts/stress_experimental_market.py` tests 14 groups of 30,000 with
seed 111 through the two public builders. Here failure means None,
infinity or zero on a quote with a finite, representable positive root.

| Population | Cases | Baseline failures | New failures |
|---|---:|---:|---:|
| One tick below cap, OTM | 30,000 | 1,868 | 0 |
| One tick below cap, ATM | 30,000 | 7,357 | 0 |
| Subnormal normalized beta, large moneyness (formerly unsupported) | 60,000 | 60,000 | 0 |
| Minimum tick market price | 30,000 | 15,202 | 0 |
| Adjacent F and K, tiny quote | 30,000 | 15,619 | 0 |
| Very wide market scales | 30,000 | 1,303 | 0 |
| High price, deep ITM and subnormal market units | 90,000 | 0 | 0 |
| Core, wide, central and microscopic normalized controls | 120,000 | 0 | 0 |

All 120,000 normalized controls retained identical output bits. On a
separately generated 200 roots per group (one-year expiry for market quotes), the largest observed absolute
errors in units of the nearest root's binary64 spacing were **1.585**
for market quotes and **0.875** for normalized inputs (rounded up).
This check uses an independent high-precision erfc equation with a sign
bracket, or erfinv at ATM. Committed regression fixtures additionally
use seed-free bisection or direct erfinv at two precisions.

A separate adjacent-price sweep (22,000 groups per region) found no
reversals at the join or in the cap, upper, underflow and wide-midpoint
groups. Both versions had the same two one-ULP reversals near a 22%
price/cap ratio. There is **no global monotonicity claim**.

```sh
export RUSTFLAGS="-C target-cpu=native -C target-feature=+fma"
git worktree add --detach ../iv-base 9c7d17e
cargo test --locked --features experimental
python3 scripts/verify_finish_scalar_bridge.py
python3 scripts/verify_finish_transfer.py --samples 80000
# Both of the following require mpmath:
python3 scripts/generate_experimental_market.py
python3 scripts/stress_experimental_market.py --base ../iv-base --neighbors 22000
```

### Arithmetic policy in a source checkout

The original checkout forced LLVM `-fp-contract=fast` on x86-64 Linux,
AArch64 Linux and Apple Silicon. This can silently fuse a multiplication
and addition that the algorithm needs to round separately. Remove the
checkout override rather than weakening the source-bit and fallback tests.
Experimental still requests fused rounding explicitly via scalar
`f64::mul_add` and SIMD `mul_add_precise`, independent of the crate's
`fma` feature. The latter still controls optional fusion in the shared
kernels. Neither the default solver selection nor the C++ benchmark flags
change. This checkout setting affects other kernels built from the same
directory too; their last bits can change where the old compiler flag
contracted an ordinary expression.

On the same source and x86-64 host as the timing below, toggle only the
previous Cargo configuration. Counts include doctests in release mode
before adding three dispatch tests specific to generic x86-64.
Portable means no CPU-specific flags; native enables hardware FMA with
a Cargo **target configuration**, leaving the checkout options in force.

| Target | Features | Previous checkout | Without forced contraction |
|---|---|---:|---:|
| portable | default | 87/87 | 87/87 |
| portable | experimental | 128/128 | 128/128 |
| portable | experimental,fma | 128/128 | 128/128 |
| native | default | 86/87 | 87/87 |
| native | experimental | 125/128 | 128/128 |
| native | experimental,fma | 126/128 | 128/128 |

The two Experimental failures were a low-component signed-zero mismatch
and the microscopic LBR fallback regression (`rho_J=10.00117` instead of
below one). With the shared `fma` feature disabled, the solver provider
test also differed by one ULP. All three already reproduce on the
pre-change main branch. This is a local x86-64 result, not an ARM test.

```sh
# Old policy only for the negative control. Both commands use the same code.
unset RUSTFLAGS
previous=$(mktemp)
git show 9c7d17e:.cargo/config.toml > "$previous"
native='target.x86_64-unknown-linux-gnu.rustflags=["-C","target-cpu=native","-C","target-feature=+fma"]'
cargo --config "$previous" --config "$native" test --release --locked --features experimental --no-fail-fast
cargo --config "$native" test --release --locked --features experimental --no-fail-fast
# Omit --config "$native" for the portable pair.
```

The original native CI tests and the timing below set `RUSTFLAGS` explicitly.
That replaces (rather than appends to) Cargo's target rustflags, so
those checks alone did not expose the checkout issue. Rebuilding the
timed candidate with the same explicit flags after the configuration
change produced a byte-identical benchmark executable. Explicitly adding
`-fp-contract=fast` back in one's own build still violates the arithmetic
assumptions.

### Native timing before runtime dispatch

Same AMD EPYC 9V74 host, rustc 1.100.1, LLVM 23, x86-64 native/FMA,
`experimental` only, bench LTO. Six alternating ABBA/BAAB blocks,
262,144 inversions per round, three rounds per process, one fixed CPU.
Entries are median ns/call (empirical p10–p90 of 36 round means).
The benchmark preflights every input and checks aggregate checksums;
an equal checksum does not establish per-case identity.

| Case | Baseline | Candidate | Change |
|---|---:|---:|---:|
| `rank_small2` | 131.40 (128.21–134.71) | 126.85 (124.17–134.05) | -3.47% |
| `rank_small3` | 136.99 (135.99–141.78) | 131.56 (130.71–136.46) | -3.97% |
| `rank_core4` | 134.62 (131.87–141.50) | 118.68 (117.01–126.60) | -11.84% |
| `finite_seed` | 136.93 (135.79–140.34) | 118.63 (117.27–123.66) | -13.36% |
| `wing_seed` | 129.74 (128.05–132.93) | 125.71 (123.47–129.55) | -3.11% |
| `lower_middle` | 138.31 (135.70–140.45) | 133.56 (131.19–137.62) | -3.43% |
| `upper_middle` | 168.42 (166.28–172.60) | 149.55 (147.43–155.27) | -11.20% |
| `mixed_normalised` | 135.81 (133.50–139.46) | 125.59 (122.96–131.32) | -7.52% |
| `mixed_full` | 159.50 (154.84–173.31) | 133.57 (129.69–141.90) | -16.26% |
| `central_deferred` | 70.38 (69.53–71.94) | 67.01 (66.18–68.19) | -4.79% |
| `central_shape1` | 71.29 (70.99–74.68) | 68.42 (68.22–70.96) | -4.02% |
| `mixed_near_atm` | 77.67 (76.53–81.58) | 74.31 (73.29–76.81) | -4.33% |
| `large_lower` | 203.44 (202.48–205.16) | 200.14 (199.17–201.36) | -1.62% |

An early version using the log solver for the entire top quarter made
the mixed full API about 15% slower; the direct gap seed avoids that cost.
In a separate same-binary comparison, mixed full medians were 132.37 ns
(Experimental), 202.74 (Hybrid) and 230.77 (Jaeckel). This is not a
universal ordering. At **exact ATM**, Hybrid and Jaeckel took about
10 ns versus 17.69 for Experimental. A short ATM A/B run was noisy
(+30%, one block +101%); repeating with twelve blocks, four rounds and
1,048,576 calls gave 17.56 vs 17.69 ns (+0.72%, mixed block signs).
No ATM speedup is claimed. Extremely small and formerly rejected inputs
have different costs and are not timed by the mixed benchmark.

```sh
# With the same RUSTFLAGS as above, build each unmodified bench harness.
for dir in ../iv-base .; do
  (cd "$dir" && mkdir -p target && cargo bench --locked --features experimental \
    --bench implied_black_vol_paths --no-run --message-format=json > target/iv-build.jsonl)
done
exe() {
  python3 -c 'import json,sys
print(next(r["executable"] for r in map(json.loads,open(sys.argv[1]))
           if r.get("executable") and r["target"]["name"] == "implied_black_vol_paths"))' \
    "$1/target/iv-build.jsonl"
}
taskset -c 6 python3 benches/study_finish_cost.py --base "$(exe ../iv-base)" \
  --candidate "$(exe .)" --iterations 262144 --rounds 3 --blocks 6 \
  --output target/iv-cost.json
```

### Isolating runtime FMA dispatch

This second comparison starts from **b0b91cd** (the preceding market and
rounding fixes already applied), **not** from main. Same host, toolchain,
bench harness and feature set as above. Generic means **no RUSTFLAGS** on
x86-64, run on the same FMA-capable CPU as native. It is not a measurement
on old hardware. LTO is the repository bench setting. The separate
no-LTO experiment sets `CARGO_PROFILE_BENCH_LTO=off` on **both** builds.

Explicit `mul_add` is part of the compensated formulas. Replacing it by
`x*y+z` would invalidate them. On generic x86-64, a diagnostic build
linked with GNU `--wrap=fma` saw **97.63 → 1.29** external calls per mixed
full inverse and **98.03 → 1.29** per normalized inverse. These are counted
calls, not claims that libc emulates a multiply-add in software. For each
case subtract counts at 4,096 from counts at 8,192 iterations (one round),
divide by 4,096 and use uninstrumented executables for all timings.

* Dispatch whole seed, finish, central, upper and large-iteration kernels.
  The pinned `fearless_simd` runtime token requires its **full** AVX2
  feature set, including FMA. Merely selecting an outer entry point left
  about 90 external calls per quote. Keep the non-inlined work outside
  the loop and share a single finish across seeds to limit code growth.
* Without LTO, the first implementation regressed on near-ATM inputs.
  The generic two-lane interface could call two identity conversions
  at every Horner stage. Call the same `mul_add_precise_f64x2` backend
  method directly. In 1.0.0, `SimdFloat::mul_add_precise` simply makes
  this call after converting the two operands with the identity
  `SimdFrom<T, S> for T`. No lane or rounding changes. The source checks
  restore this exact spelling and the named dispatch edits before
  comparing to the original bindings.
* No runtime gate for targets with static FMA or on non-x86-64. An
  insufficient CPU feature set uses the baseline implementation. The
  direct two-lane call also benefits native builds without LTO. Nothing
  here changes solver routing, a formula, an iteration limit, or a guard.

Median ns/call, empirical p10–p90 of round means. LTO rows: eight
alternating blocks, four rounds of 524,288 inversions per process (64
samples per version). No LTO: six blocks, three rounds of 262,144 (36).
The longer LTO repeat follows a first pass with conspicuous outliers.

| Build | Case | Before | After | Change |
|---|---|---:|---:|---:|
| generic, LTO | `mixed_full` | 314.66 (302.67–376.86) | 141.27 (139.13–148.32) | -55.10% |
| generic, LTO | `mixed_normalised` | 318.48 (296.29–382.74) | 141.74 (138.63–148.48) | -55.50% |
| generic, LTO | `mixed_near_atm` | 287.03 (267.14–355.39) | 76.33 (75.19–78.38) | -73.41% |
| native, LTO | `mixed_full` | 132.42 (129.47–140.26) | 130.29 (128.20–138.15) | -1.61% |
| native, LTO | `mixed_normalised` | 128.27 (124.62–135.03) | 127.22 (124.53–133.91) | -0.82% |
| native, LTO | `mixed_near_atm` | 74.83 (74.15–76.69) | 75.67 (74.77–77.26) | +1.13% |
| generic, no LTO | `mixed_full` | 607.46 (585.31–645.30) | 190.90 (187.70–195.73) | -68.57% |
| generic, no LTO | `mixed_normalised` | 591.25 (569.74–678.10) | 182.68 (177.34–206.76) | -69.10% |
| generic, no LTO | `mixed_near_atm` | 310.58 (274.61–362.07) | 84.03 (82.89–91.54) | -72.94% |
| native, no LTO | `mixed_full` | 388.17 (378.90–420.24) | 178.43 (172.93–201.88) | -54.03% |
| native, no LTO | `mixed_normalised` | 378.01 (365.84–450.13) | 170.24 (163.41–296.89) | -54.96% |
| native, no LTO | `mixed_near_atm` | 77.58 (76.92–79.55) | 75.57 (75.06–80.20) | -2.58% |

In the initial 13-case LTO sweep (six blocks), all generic medians
fell by 39.7–77.7%. Native medians changed by −1.7% to +2.7%.
The native/LTO central paths have a small cost: a further eight-block
check at 1,048,576 calls per round gave 68.09 → 68.71 ns for
`central_deferred` (+0.91%) and 70.22 → 71.57 ns for `central_shape1`
(+1.92%), both slower in all eight blocks. The initial +2.67% for
`rank_small2` fell to +0.21% with mixed signs. We do not claim a native
LTO speedup. With LTO disabled, seven generic categories all improved
(61–73%), as did both native mixed benchmarks.

The generic benchmark executable grew **825,544 → 901,848 bytes**
(+9.2%, ELF `.text` 580,806 → 651,718); native grew 770,816 → 771,448
bytes (`.text` 527,638 → 528,326). These are whole test executables,
not estimates of an application's marginal size.

The public-builder replay against b0b91cd produced identical positive
finite outputs on 420,000 stress quotes, 1,100,000 adjacent quotes
and 2,800 reference inputs in **each** of the generic and native
release builds. This includes the same two one-ULP reversals noted above.
Generic release tests passed on rustc 1.89.0 (the SIMD dependency's
minimum) and 1.100.1. The same generic binary set passed 57 selected
Experimental/solver tests per QEMU CPU: `Nehalem`, `max`, `max,-fma`
and `max,-avx2`. AArch64 Linux musl passed 122 tests under QEMU.
AArch64 Linux GNU, Apple Silicon and wasm32 were cross-built only.
No timing claim is made for any of those targets.

```sh
# Use the exe() helper from the preceding example; choose an available core.
git worktree add --detach ../iv-before-dispatch b0b91cd
unset RUSTFLAGS CARGO_PROFILE_BENCH_LTO
# For native set RUSTFLAGS as above. For no LTO export CARGO_PROFILE_BENCH_LTO=off.
for dir in ../iv-before-dispatch .; do
  (cd "$dir" && mkdir -p target && cargo bench --locked --features experimental \
    --bench implied_black_vol_paths --no-run --message-format=json > target/iv-build.jsonl)
done
taskset -c 6 python3 benches/study_finish_cost.py --base "$(exe ../iv-before-dispatch)" \
  --candidate "$(exe .)" --iterations 524288 --rounds 4 --blocks 8 \
  --cases mixed_full mixed_normalised mixed_near_atm upper_middle large_lower \
  --output target/iv-dispatch.json
# Release correctness (not the benchmark profile; requires mpmath).
cargo test --release --locked --features experimental
python3 scripts/stress_experimental_market.py --base ../iv-before-dispatch \
  --neighbors 22000 --require-identical
```
