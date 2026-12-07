# Implied Vol

[![Crates.io](https://img.shields.io/crates/v/implied-vol)](https://crates.io/crates/implied-vol)
[![Actions status](https://github.com/nakashima-hikaru/implied-vol/actions/workflows/ci.yaml/badge.svg)](https://github.com/nakashima-hikaru/implied-vol/actions)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

Black and Bachelier implied volatility and European option prices in pure Rust.
The default build has no required dependencies. Builders validate inputs, and
calculations support custom special functions through the `SpecialFn` trait.

## Getting started

```toml
[dependencies]
implied-vol = "2.1"
```

```rust
use implied_vol::{DefaultSpecialFn, ImpliedBlackVolatility};

let option = ImpliedBlackVolatility::builder()
    .option_price(10.0)
    .forward(100.0)
    .strike(100.0)
    .expiry(1.0)
    .is_call(true)
    .build()
    .unwrap();

let volatility = option.calculate::<DefaultSpecialFn>().unwrap();
assert!(volatility.is_finite());
```

Prices are undiscounted; apply discounting outside the library. The Black
implied-volatility builder returns annualized volatility. The normalized builder
takes log-moneyness and normalized price, and returns total volatility `sigma * sqrt(T)`.

The crate also provides builders for Bachelier implied volatility, Black and
Bachelier option prices, and normalized Black prices. See the
[API documentation](https://docs.rs/implied-vol/) for their inputs and return values.

## Choose a Black solver

`calculate::<SpFn>()` always uses `solver::Hybrid`. Select a solver explicitly with
`calculate_with::<S>()` on either Black implied-volatility builder:

```rust
use implied_vol::{ImpliedBlackVolatilityNormalised, solver::Jaeckel};

let option = ImpliedBlackVolatilityNormalised::builder()
    .log_moneyness(-0.1)
    .normalised_price(0.05)
    .build()
    .unwrap();
let volatility = option.calculate_with::<Jaeckel>().unwrap();
```

| Solver type | Availability | Method |
|---|---|---|
| `solver::Hybrid` | Always | Let's Be Rational + FlashIV for selected low-price inputs |
| `solver::Jaeckel` | Always | Let's Be Rational |
| `solver::FlashIv` | `flashiv` feature | FlashIV paper's fixed-count Algorithm 1 |
| `solver::Experimental` | `experimental` feature | Author's own implementation |
| `solver::VolfiBook` | `volfi_book` feature | Research port of volfi's whole-book direct charts, with Experimental fallback |
| `solver::VolfiBookSinh` | `volfi_book` feature | Research-only equivalent-coordinate variant |

Solver features add types and leave the default solver selection unchanged. FlashIv
and Experimental can be enabled together:

```toml
implied-vol = { version = "2.1", features = ["flashiv", "experimental"] }
```

Then use `calculate_with::<solver::FlashIv>()` or
`calculate_with::<solver::Experimental>()`. Hybrid, Jaeckel, and FlashIv default to
`DefaultSpecialFn`; use `solver::Jaeckel<MySpecialFn>` to choose your own provider.
Experimental preserves its own special functions and explicit FMA arithmetic.

`calculate_explicit::<SpFn>()` remains a separate inverse-Gaussian Black formula.
Black solver selection does not change pricing or Bachelier inversion.

## Features

| Feature | Effect |
|---|---|
| `flashiv` | Makes `solver::FlashIv` available |
| `experimental` | Makes `solver::Experimental` available |
| `volfi_book` | Adds the experimental `VolfiBook` and `VolfiBookSinh` solvers, and enables `experimental` |
| `fma` | Enables optional FMA arithmetic in shared numerical kernels |
| `cxx_bench` | Builds the bundled C++ comparison implementation; requires a C++ compiler |

### Experimental volfi whole-book research

On this source branch, `volfi_book` enables an **opt-in research port of volfi's
whole-book direct A/B charts**. It is **not the complete four-chart C++ volfi
engine**: inputs outside the direct charts use the existing Experimental solver,
and Rust's standard `exp_m1` / `ln_1p` replace volfi's vectorizable custom
transcendental kernels. This feature does **not** change the default solver.

```toml
# Local checkout of this research branch; volfi_book is not yet published to crates.io.
implied-vol = { path = "../implied-vol", features = ["volfi_book"] }
```

```rust
use implied_vol::{ImpliedBlackVolatilityNormalised, solver::VolfiBook};

let option = ImpliedBlackVolatilityNormalised::builder()
    .log_moneyness(-0.2).normalised_price(0.05)
    .build().unwrap();
let s = option.calculate_with::<VolfiBook>().unwrap();
assert!(s > 0.0);
```

The baseline whole-book chart can fail `rho_J<1`. A research
variant, `solver::VolfiBookB17Final`, restores upstream's 17th conformal
row and compensates final volatility reconstruction. It meets `rho_J<1`
on **1,327 finite independent-reference tests** (495 archived seams plus
832 new high-precision Black roots), with maximum observed values 0.905
and 0.807, respectively. This is not a whole-domain precision proof.

On a same-host scalar synthetic 4,096-quote **chart-only** workload,
`VolfiBookB17Final` is **2.71% faster** than `Experimental`, but it
is **25.42% slower** on the broader market-like synthetic population.
The full original C++ volfi AVX2/AVX-512 method was not benchmarked.
Thus it remains a research solver, **not a substitute for Experimental**.
Numerical derivations and benchmark provenance are linked below.

- [Volfi whole-book port: research results and reproducibility](docs/volfi-book-study.md)
- [2026-11-08: compensated final volatility and 17th conformal row](docs/volfi-error-localization.md)

## Performance and precision

2026-10-06 median time per calculation on Apple M1 and Rust 1.98.1, using native
CPU optimization and LTO, the optional `fma` feature disabled, and 24 samples
per solver from the same executable with rotating solver order. The mixed
workloads contain 4,096 seeded synthetic OTM calls; prices and builders are
prepared before timing.

| Solver | Mixed normalized | Mixed full API | Accuracy |
|---|---:|---:|---|
| Hybrid (default) | 176.9 ns | 197.1 ns | Targets Jäckel's maximum attainable precision; some edge cases fall short |
| Jaeckel | 198.1 ns | 219.2 ns | Targets Jäckel's maximum attainable precision; some edge cases fall short |
| FlashIv | 178.0 ns | 200.2 ns | Paper method; can lose accuracy near ATM |
| Experimental | 123.9 ns | 140.6 ns | Targets Jäckel's maximum attainable precision |

These are local measurements on synthetic inputs; no solver is fastest in
every region. Detailed performance and accuracy comparisons are linked below.

Jäckel's maximum attainable precision accounts for how option-price rounding
affects implied volatility: more sensitive inputs allow a larger error. The
accuracy column describes each solver's precision objective. Measured accuracy,
error definitions, and numerical limits are in
the numerical notes below.

FlashIv follows the paper's fixed iteration count and has a different accuracy
trade-off from Hybrid. Its direct erfcx subtraction can lose digits near ATM;
returning a finite result does not certify convergence.

- [Performance results and reproducible benchmarks](docs/performance.md)
- [Experimental common-finish scalar/twofold optimization (accepted for opt-in Experimental)](docs/experimental-finish-scalar-cost.md)
- [Experimental IEEE-754 precision-certificate transfer and remaining obligations](docs/experimental-finish-transfer.md)
- [Algorithms, accuracy contracts, and numerical limits](docs/numerics.md)

## Algorithm references

| Implementation / API | Algorithm and reference |
|---|---|
| `solver::Hybrid` | [Let's Be Rational](https://www.jaeckel.org/LetsBeRational.pdf), with [FlashIV](https://arxiv.org/abs/2605.29102v1) for selected low-price inputs |
| `solver::Jaeckel` | Peter Jäckel's [Let's Be Rational](https://www.jaeckel.org/LetsBeRational.pdf) |
| `solver::FlashIv` | [FlashIV, Algorithm 1](https://arxiv.org/abs/2605.29102v1) |
| `solver::Experimental` | Author's own implementation |
| `ImpliedNormalVolatility` | Peter Jäckel's [Implied Normal Volatility](https://www.jaeckel.org/ImpliedNormalVolatility.pdf), for Bachelier inversion |
| `calculate_explicit()` on the Black implied-volatility builders | [An Explicit Solution to Black-Scholes Implied Volatility](https://arxiv.org/abs/2604.24480), using the inverse-Gaussian representation |

The FlashIV paths in Hybrid and FlashIv use initial estimates from
[Li and Lee, equation 42 and seed coefficients](https://mpra.ub.uni-muenchen.de/6867/1/MPRA_paper_6867.pdf).
