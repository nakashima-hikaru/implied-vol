//! Native Rust implementation of the experimental normalized Black implied volatility solver.
//!
//! The author's own implementation, ported from `implied-black-volatility`.
//! The numerical modules use imported seed and Mills tables, compensated arithmetic,
//! native vector lanes, and an internal Jaeckel translation. The AS1 asymptotic seed
//! includes the next inverse-logarithm term and a certified degree-five atan
//! approximation; see `docs/numerics.md` for the conditional precision contract.
//!
//! The inputs are `a = abs(ln(F/K))` and the undiscounted out-of-the-money
//! option price divided by `sqrt(F*K)`. The result is **total** volatility,
//! `sigma * sqrt(T)`. The full builder uses a separate market-price route
//! when rounding to the normalized coordinates would lose information.
//!
//! The numerical contract targets finite `a >= 0` and positive normal prices
//! below the exact cap `exp(-a/2)`. Specialized tiny-price paths
//! are retained, but a uniform contract for all subnormal prices is not claimed.
//! Uses its own math functions, explicit fused multiply-add, and the platform's
//! standard math library. These fused operations are retained independently of
//! this crate's `fma` feature. Requires round-to-nearest, gradual underflow, and
//! no unsafe reassociation. No C ABI entry points are imported.

// Keep the source's explicit range guards and NaN-rejecting comparisons visible.
#![allow(clippy::manual_range_contains, clippy::neg_cmp_op_on_partial_ord)]
// Preserve the imported literals, guarded index casts, control flow, and exact
// fused/unfused arithmetic. These observed style lints would otherwise suggest
// rewriting the numerical program; the allowances apply only to this module.
#![allow(
    clippy::bool_to_int_with_if,
    clippy::cast_lossless,
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    clippy::cast_precision_loss,
    clippy::cast_sign_loss,
    clippy::collapsible_else_if,
    clippy::doc_markdown,
    clippy::if_not_else,
    clippy::items_after_statements,
    clippy::manual_assert_eq,
    clippy::manual_let_else,
    clippy::manual_midpoint,
    clippy::missing_const_for_fn,
    clippy::redundant_else,
    clippy::redundant_pub_crate,
    clippy::suboptimal_flops,
    clippy::suspicious_operation_groupings,
    clippy::unreadable_literal,
    clippy::useless_let_if_seq,
    clippy::wildcard_imports
)]

// If FMA is not part of the x86-64 compilation target, explicit mul_add
// can become a libm call at *every* Horner stage. Dispatch whole kernels,
// never individual operations. In fearless_simd 1.0 the safe Avx2 token
// requires the x86-64-v3 set (including FMA); Level::new caches detection.
// The closure and its large callees must inline into vectorize's target-
// feature boundary. Leaving a helper out of line is correct but can
// silently move its entire polynomial back to the baseline instructions.
// Keep the original expressions, including independently rounded products.
#[cfg(all(target_arch = "x86_64", not(target_feature = "fma")))]
macro_rules! fma_kernel {
    ($call:expr) => {{
        use fearless_simd::Simd;
        if let Some(cpu) = fearless_simd::Level::new().as_avx2() {
            cpu.vectorize(
                #[inline(always)]
                move || $call,
            )
        } else {
            $call
        }
    }};
}
// A native FMA build and every other architecture use the original
// code directly. No additional CPU requirement, no relaxed contraction.
#[cfg(not(all(target_arch = "x86_64", not(target_feature = "fma"))))]
macro_rules! fma_kernel {
    ($call:expr) => {
        $call
    };
}

mod lanes;
mod large;
mod large_constants;
mod lbr_fallback;
pub(crate) mod market;
mod math;
mod mills_constants;
mod small;

/// Invert the normalized out-of-the-money Black price to total volatility.
///
/// `a` is absolute log-moneyness, `b` is price divided by `sqrt(F*K)`.
/// Returns `NaN` for unsupported or invalid inputs, following the experimental dispatcher.
/// This function allocates no memory and calls no C++ solver.
#[inline]
pub fn implied_total_volatility(a: f64, b: f64) -> f64 {
    if a <= 10.0 {
        small::solve(a, b)
    } else {
        large::solve(a, b)
    }
}

#[cfg(all(test, target_arch = "x86_64", not(target_feature = "fma")))]
#[test]
fn dispatched_kernel_distinguishes_fused_and_separate_rounding() {
    // x*y = 1-2^-54 is a tie between 1 and its predecessor.
    let x = std::hint::black_box(1.0 + f64::from_bits(996_u64 << 52));
    let y = std::hint::black_box(1.0 - f64::from_bits(996_u64 << 52));
    let (fused, separate) = fma_kernel!((x.mul_add(y, -1.0), x * y - 1.0));
    assert_eq!(fused.to_bits(), (-f64::from_bits(969_u64 << 52)).to_bits());
    assert_eq!(separate.to_bits(), 0.0_f64.to_bits());
}
