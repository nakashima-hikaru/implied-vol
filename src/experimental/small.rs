//! v40 dispatcher retained by experimental for a <= 10, with independent SIMD evaluation lanes.
#![allow(non_snake_case)]
mod central;
mod constants;
mod density;
mod direct_d;
#[cfg(test)]
mod finish_optimization_tests;
#[cfg(test)]
mod rank3_tests;
mod upper;
use crate::experimental::lanes::F64x2;
use crate::experimental::math::inverse_norm_cdf;
use crate::experimental::mills_constants::{M_COEFF_HI, M_COEFF_LO};
pub(super) use central::market_tail;
use constants::*;
pub(super) use upper::market_upper;

#[derive(Clone, Copy, Debug)]
struct Pair {
    hi: f64,
    lo: f64,
}
impl Pair {
    const fn new(hi: f64, lo: f64) -> Self {
        Self { hi, lo }
    }
    const fn from(hi: f64) -> Self {
        Self { hi, lo: 0.0 }
    }
    #[inline]
    fn value(self) -> f64 {
        self.hi + self.lo
    }
}
#[inline]
fn fma(a: f64, b: f64, c: f64) -> f64 {
    a.mul_add(b, c)
}
// FastTwoSum after selecting the larger magnitude. There is no
// assumption on operand order, including after cancellation or underflow.
#[inline]
fn sum_error(a: f64, b: f64, sum: f64) -> f64 {
    if a.abs() >= b.abs() {
        (a - sum) + b
    } else {
        (b - sum) + a
    }
}
#[inline]
fn add(a: Pair, b: Pair) -> Pair {
    let s = a.hi + b.hi;
    let e = sum_error(a.hi, b.hi, s) + (a.lo + b.lo);
    let h = s + e;
    Pair::new(h, (s - h) + e)
}
#[inline]
fn sub(a: Pair, b: Pair) -> Pair {
    add(a, Pair::new(-b.hi, -b.lo))
}
// The TwoSum residual already rounds back to the same high component.
// Adding +0.0 reproduces the old second pass's signed-zero convention.
#[inline]
fn renormalize(hi: f64, lo: f64) -> Pair {
    let s = hi + lo;
    Pair::new(s + 0.0, sum_error(hi, lo, s))
}
#[inline]
fn mul(a: Pair, b: Pair) -> Pair {
    let h = a.hi * b.hi;
    let l = fma(a.hi, b.hi, -h);
    let l = fma(a.hi, b.lo, l);
    let l = fma(a.lo, b.hi, l);
    renormalize(h, l + a.lo * b.lo)
}
#[inline]
fn div(a: Pair, b: Pair) -> Pair {
    let h = a.hi / b.hi;
    let r = sub(a, mul(Pair::from(h), b));
    renormalize(h, (r.hi + r.lo) / b.hi)
}
#[inline]
fn scale(a: Pair, b: f64) -> Pair {
    // Specialized multiplication by a scalar: the second low component
    // is exactly zero. The two live FMA operations retain their original
    // order, as does the final Pair normalization.
    let hi = a.hi * b;
    let lo = fma(a.hi, b, -hi);
    let lo = fma(a.lo, b, lo);
    renormalize(hi, lo)
}

// A binary64 square has at most 106 exact significand bits.
// Above 2^-900, its FMA product residual is exactly representable even
// in the lowest possible nonzero binade (no subnormal residual rounding).
// Near underflow, old mul+renormalization can change the rounded high:
// use the original operation there, not just high.is_normal().
#[inline]
fn square_scalar(x: f64) -> Pair {
    let high = x * x;
    if high >= f64::from_bits(0x07b0_0000_0000_0000) && high.is_finite() {
        // The old add(high,low) makes exact zero +0 even when the
        // FMA residual alone is -0. Preserve both component sign bits.
        Pair::new(high, fma(x, x, -high) + 0.0)
    } else {
        mul(Pair::from(x), Pair::from(x))
    }
}

// Scaling a normalized twofold number by 1/2 is exact in the
// normal range, including the rounded low residual. Canonicalize
// signed zero exactly as old mul's final l + a.lo*0.0 does.
#[inline]
fn scale_negative_half(a: Pair) -> Pair {
    if a.hi >= f64::from_bits(0x20b0_0000_0000_0000) {
        Pair::new(-0.5 * a.hi, -0.5 * a.lo + 0.0)
    } else {
        scale(a, -0.5)
    }
}

#[inline]
fn mills_index(x: f64) -> Option<usize> {
    let k = (2.0 * x).floor() as i32;
    if (-12..32).contains(&k) {
        Some((k + 12) as usize)
    } else {
        None
    }
}
#[inline]
fn single_mills(xx: Pair, n: usize) -> Pair {
    let Some(k) = mills_index(xx.hi) else {
        return Pair::new(f64::NAN, f64::NAN);
    };
    let c = &M_COEFF_HI[k];
    let cl = &M_COEFF_LO[k];
    let x = sub(xx, Pair::from((2.0 * (k as f64 - 12.0) + 1.0) * 0.25));
    let mut p = c[n];
    for i in (3..n).rev() {
        p = fma(p, x.hi, c[i]);
    }
    let mut lo = 0.0;
    for i in (0..3).rev() {
        let prod = p * x.hi;
        let mut err = fma(p, x.hi, -prod) + p * x.lo;
        let sm = prod + c[i];
        // Here h >= 0. Coefficient dominance in these three stages
        // is checked by scripts/verify_experimental_fastsum.py.
        err += (prod - (sm - c[i])) + cl[i];
        lo = fma(lo, x.hi, err);
        p = sm;
    }
    Pair::new(p, lo)
}
#[cfg_attr(
    all(target_arch = "x86_64", not(target_feature = "fma")),
    inline(always)
)]
#[cfg_attr(not(all(target_arch = "x86_64", not(target_feature = "fma"))), inline)]
fn dual_mills(x: Pair, y: Pair, sum: bool) -> Pair {
    let (Some(kx), Some(ky)) = (mills_index(x.hi), mills_index(y.hi)) else {
        return Pair::new(f64::NAN, f64::NAN);
    };
    let n = usize::from(mills_degree[kx].max(mills_degree[ky]));
    let a = &M_COEFF_HI[kx];
    let b = &M_COEFF_HI[ky];
    let al = &M_COEFF_LO[kx];
    let bl = &M_COEFF_LO[ky];
    let x = sub(x, Pair::from((2.0 * (kx as f64 - 12.0) + 1.0) * 0.25));
    let y = sub(y, Pair::from((2.0 * (ky as f64 - 12.0) + 1.0) * 0.25));
    let h = F64x2::new(x.hi, y.hi);
    let l = F64x2::new(x.lo, y.lo);
    let mut p = F64x2::new(a[n], b[n]);
    for i in (3..n).rev() {
        p = p.mul_add(h, F64x2::new(a[i], b[i]));
    }
    let mut lo = F64x2::splat(0.0);
    for i in (0..3).rev() {
        let c = F64x2::new(a[i], b[i]);
        let cl = F64x2::new(al[i], bl[i]);
        let prod = p * h;
        let err = p.mul_add(h, -prod) + p * l;
        let sm = prod + c;
        // In the first seven rows the dominance bound can fail.
        let es = if kx >= 7 && ky >= 7 {
            prod - (sm - c)
        } else {
            let z = sm - prod;
            (prod - (sm - z)) + (c - z)
        };
        let err = err + (es + cl);
        lo = lo.mul_add(h, err);
        p = sm;
    }
    let p = p.to_array();
    let lo = lo.to_array();
    let p0 = Pair::new(p[0], lo[0]);
    let p1 = Pair::new(p[1], lo[1]);
    if sum { add(p0, p1) } else { sub(p0, p1) }
}
#[cfg_attr(
    all(target_arch = "x86_64", not(target_feature = "fma")),
    inline(always)
)]
#[cfg_attr(not(all(target_arch = "x86_64", not(target_feature = "fma"))), inline)]
fn forward_D(h: Pair, t: Pair) -> Pair {
    if t.hi <= 0.001 {
        let Some(k) = mills_index(h.hi) else {
            return Pair::new(f64::NAN, f64::NAN);
        };
        let d = sub(
            Pair::from(1.0),
            mul(h, single_mills(h, usize::from(mills_degree[k]))),
        );
        let H = h.hi * h.hi;
        let T = t.hi * t.hi;
        let i3 = fma(H + 3.0, d.hi, -1.0);
        let i5 = fma(fma(H, H + 10.0, 15.0), d.hi, -H - 7.0);
        return add(d, Pair::from(T * fma(T, i5 / 120.0, i3 / 6.0)));
    }
    // Keep the direct series inside its source-certified rounding budget.
    if t.hi <= 1.0 && (t.hi <= 0.5 || h.hi >= 2.0) {
        return direct_d::evaluate(h, t);
    }
    div(
        dual_mills(sub(h, t), add(h, t), false),
        Pair::from(2.0 * t.hi),
    )
}
// One shared finish for the finite, small-rank and wing seeds. Keeping
// this dispatch boundary separate avoids cloning the entire direct-D
// recurrence into each seed branch of the generic x86-64 binary.
#[inline]
fn finish(a: f64, b: f64, s: f64) -> f64 {
    fma_kernel!(finish_kernel(a, b, s))
}

#[cfg_attr(
    all(target_arch = "x86_64", not(target_feature = "fma")),
    inline(always)
)]
fn finish_kernel(a: f64, b: f64, s: f64) -> f64 {
    let hv = a / s;
    let h = Pair::new(hv, fma(-hv, s, a) / s);
    let t = Pair::from(s * 0.5);
    if !(h.hi >= 0.0 && h.hi <= 8.0 && t.hi > 0.0 && t.hi < 5.5 && h.hi + t.hi < 15.5) {
        return f64::NAN;
    }
    let hh = mul(h, h);
    let tt = square_scalar(t.hi);
    let D = forward_D(h, t);
    if !(D.hi > 0.0 && D.hi.is_finite()) {
        return f64::NAN;
    }
    let exponent = scale_negative_half(add(hh, tt));
    let sv = density::scaled_vega(exponent, s);
    let residual = (fma(-sv.hi, D.hi, b) - sv.hi * D.lo) - sv.lo * D.hi;
    let n = residual / sv.hi;
    let H2 = hh.hi - tt.hi;
    // Revert the local price series through n^3. The seed error is small
    // enough for the fourth-order remainder; no iterative refinement is needed.
    let Q = 3.0 * hh.hi + tt.hi;
    let c2 = -0.5 * H2;
    let c3 = (2.0 * (H2 * H2) + Q) / 6.0;
    let ds = n * fma(n, fma(n, c3, c2), 1.0);
    fma(s, ds, s)
}
#[cfg_attr(
    all(target_arch = "x86_64", not(target_feature = "fma")),
    inline(always)
)]
#[cfg_attr(not(all(target_arch = "x86_64", not(target_feature = "fma"))), inline)]
fn tensor_seed<const NJ: usize, const NI: usize>(c: &[[f64; 12]; NJ], x: f64, y: f64) -> f64 {
    let mut rows = [0.0; 12];
    let paired = NI - NI % 2;
    let arg = F64x2::splat(y);
    for i in (0..paired).step_by(2) {
        let mut v = F64x2::new(c[NJ - 1][i], c[NJ - 1][i + 1]);
        for j in (0..NJ - 1).rev() {
            v = v.mul_add(arg, F64x2::new(c[j][i], c[j][i + 1]));
        }
        rows[i..i + 2].copy_from_slice(&v.to_array());
    }
    if !NI.is_multiple_of(2) {
        let i = NI - 1;
        rows[i] = c[NJ - 1][i];
        for j in (0..NJ - 1).rev() {
            rows[i] = fma(rows[i], y, c[j][i]);
        }
    }
    let mut r = 0.0;
    for i in (0..NI).rev() {
        r = fma(r, x, rows[i]);
    }
    r
}
#[cfg_attr(
    all(target_arch = "x86_64", not(target_feature = "fma")),
    inline(always)
)]
#[cfg_attr(not(all(target_arch = "x86_64", not(target_feature = "fma"))), inline)]
fn rank_seed<const DEGREE: usize>(t: (&[f64], usize), x: f64, y: f64) -> f64 {
    // The upper-gap tables retain their original degree-eight factors.
    const { assert!(DEGREE == 8) };
    let (c, rank) = t;
    match rank {
        2 => rank_seed_shape::<8, 8, 4, 36>(
            c.first_chunk::<36>().expect("rank coefficients"),
            rank,
            x,
            y,
        ),
        3 => rank_seed_shape::<8, 8, 6, 54>(
            c.first_chunk::<54>().expect("rank coefficients"),
            rank,
            x,
            y,
        ),
        4 => rank_seed_shape::<8, 8, 8, 72>(
            c.first_chunk::<72>().expect("rank coefficients"),
            rank,
            x,
            y,
        ),
        _ => unreachable!("rank factors"),
    }
}
#[inline]
fn adaptive_rank_seed(t: (&[f64], usize), degrees: [u8; 2], x: f64, y: f64) -> f64 {
    fma_kernel!(adaptive_rank_seed_kernel(t, degrees, x, y))
}

#[cfg_attr(
    all(target_arch = "x86_64", not(target_feature = "fma")),
    inline(always)
)]
fn adaptive_rank_seed_kernel(t: (&[f64], usize), degrees: [u8; 2], x: f64, y: f64) -> f64 {
    // Generated per-table degrees select fixed Horner chains and packed array sizes.
    let (c, rank) = t;
    match (rank, degrees) {
        (2, [6, 5]) => rank_seed_shape::<6, 5, 4, 26>(
            c.first_chunk::<26>().expect("rank coefficients"),
            rank,
            x,
            y,
        ),
        (3, [6, 5]) => rank_seed_shape::<6, 5, 6, 39>(
            c.first_chunk::<39>().expect("rank coefficients"),
            rank,
            x,
            y,
        ),
        (3, [6, 6]) => rank_seed_shape::<6, 6, 6, 42>(
            c.first_chunk::<42>().expect("rank coefficients"),
            rank,
            x,
            y,
        ),
        (4, [6, 6]) => rank_seed_shape::<6, 6, 8, 56>(
            c.first_chunk::<56>().expect("rank coefficients"),
            rank,
            x,
            y,
        ),
        (4, [7, 5]) => rank_seed_shape::<7, 5, 8, 56>(
            c.first_chunk::<56>().expect("rank coefficients"),
            rank,
            x,
            y,
        ),
        (4, [7, 6]) => rank_seed_shape::<7, 6, 8, 60>(
            c.first_chunk::<60>().expect("rank coefficients"),
            rank,
            x,
            y,
        ),
        _ => unreachable!("rank coefficient degrees"),
    }
}
#[cfg_attr(
    all(target_arch = "x86_64", not(target_feature = "fma")),
    inline(always)
)]
#[cfg_attr(not(all(target_arch = "x86_64", not(target_feature = "fma"))), inline)]
fn rank_seed_shape<
    const X_DEGREE: usize,
    const Y_DEGREE: usize,
    const LANES: usize,
    const LENGTH: usize,
>(
    c: &[f64; LENGTH],
    rank: usize,
    x: f64,
    y: f64,
) -> f64 {
    const {
        assert!(X_DEGREE >= Y_DEGREE && X_DEGREE <= Y_DEGREE + 2);
        assert!(LANES.is_multiple_of(2) && LANES <= 8);
        assert!(LENGTH == (X_DEGREE + Y_DEGREE + 2) * (LANES / 2));
    }
    let half = LANES / 2;
    assert!(rank == half, "rank factors");
    let x_top = if X_DEGREE > Y_DEGREE {
        LENGTH - half
    } else {
        X_DEGREE * LANES
    };
    let mut values = [0.0; 8];
    if rank == 3 && LANES == 6 {
        // Evaluate the two live paired factors with the original SIMD Horner
        // chains. The third x/y factors use independent scalar fused chains.
        for k in [0, half] {
            let z = F64x2::splat(if k == 0 { x } else { y });
            let n = if k == 0 { X_DEGREE } else { Y_DEGREE };
            let top = if k == 0 {
                x_top
            } else {
                Y_DEGREE * LANES + half
            };
            let mut v = F64x2::new(c[top], c[top + 1]);
            for j in (0..n).rev() {
                v = v.mul_add(z, F64x2::new(c[j * LANES + k], c[j * LANES + k + 1]));
            }
            values[k..k + 2].copy_from_slice(&v.to_array());
        }
        let mut last_x = c[x_top + 2];
        for j in (0..X_DEGREE).rev() {
            last_x = fma(last_x, x, c[j * LANES + 2]);
        }
        values[2] = last_x;

        let mut last_y = c[Y_DEGREE * LANES + half + 2];
        for j in (0..Y_DEGREE).rev() {
            last_y = fma(last_y, y, c[j * LANES + half + 2]);
        }
        values[half + 2] = last_y;
    } else {
        // Rank-two tables use four lanes; rank-four tables use eight lanes.
        // Both retain the original degree-specific two-lane Horner evaluations.
        for k in (0..LANES).step_by(2) {
            let z = F64x2::splat(if k < half { x } else { y });
            let n = if k < half { X_DEGREE } else { Y_DEGREE };
            let top = if k < half {
                x_top + k
            } else {
                Y_DEGREE * LANES + k
            };
            let mut v = F64x2::new(c[top], c[top + 1]);
            for j in (0..n).rev() {
                v = v.mul_add(z, F64x2::new(c[j * LANES + k], c[j * LANES + k + 1]));
            }
            values[k..k + 2].copy_from_slice(&v.to_array());
        }
    }
    let mut v = values[0] * values[half];
    for k in 1..rank {
        v = fma(values[k], values[half + k], v);
    }
    v
}
#[inline]
fn wing_raw(a: f64, b: f64) -> f64 {
    if !(a >= 1e-100 && a <= 10.0 && b > 0.0 && b.is_finite()) {
        return f64::NAN;
    }
    let L = 2.0 * ((a / b).ln() - f64::from_bits(0x3fed67f1c864beb5));
    if !(L >= 16.0 && L <= 80.0) {
        return f64::NAN;
    }
    let k = if L < 32.0 { 0 } else { 1 };
    let x = (L - if k == 1 { 56.0 } else { 24.0 }) / if k == 1 { 24.0 } else { 8.0 };
    let y = fma(a, a / 50.0, -1.0);
    let factor = fma_kernel!(tensor_seed::<7, 9>(&WING_PACKED[k], x, y));
    finish(a, b, a / (L * factor).sqrt())
}
#[inline]
fn small_rank(a: f64, b: f64) -> f64 {
    let q = f64::from_bits(0x40040d931ff62706) * fma(0.5, a, b);
    if !(q >= 1e-100 && q <= 2.0) {
        return f64::NAN;
    }
    let w = ((a * 0.5) / b).ln_1p();
    if !(w >= 0.0 && w <= 8.5) {
        return f64::NAN;
    }
    let k = (if w < 2.0 {
        0
    } else if w < 5.0 {
        1
    } else {
        2
    }) * 2
        + if q <= 1.0 { 0 } else { 1 };
    let r = small_rects[k];
    finish(
        a,
        b,
        q * adaptive_rank_seed(
            small_lr[k],
            SMALL_RANK_DEGREES[k],
            (w - r[0]) * r[1],
            fma(q, q, -r[2]) * r[3],
        ),
    )
}
#[inline]
fn finite_rank(a: f64, b: f64) -> f64 {
    let z = -b.ln() - a / 2.0;
    if !(z >= 0.35 && z <= 13.0) {
        return f64::NAN;
    }
    let k = (if a < 0.25 {
        0
    } else if a < 1.0 {
        1
    } else if a < 4.0 {
        2
    } else {
        3
    }) * 5
        + (if z < 1.2 {
            0
        } else if z < 3.0 {
            1
        } else if z < 6.0 {
            2
        } else if z < 10.0 {
            3
        } else {
            4
        });
    let r = core_rects[k];
    finish(
        a,
        b,
        adaptive_rank_seed(
            core_lr[k],
            CORE_RANK_DEGREES[k],
            (a - r[0]) * r[1],
            (z - r[2]) * r[3],
        ),
    )
}
#[inline]
fn near_atm(a: f64, b: f64) -> f64 {
    let p = add(Pair::from(b), Pair::from(a / 2.0));
    let e = crate::experimental::math::erfinv(p.hi);
    let s = mul(
        Pair::from(e),
        Pair::new(
            f64::from_bits(0x4006a09e667f3bcd),
            -f64::from_bits(0x3cabdd3413b26456),
        ),
    );
    let v = f64::from_bits(0x3fd9884533d43651) * (-s.hi * s.hi / 8.0).exp();
    // Preserve the original near-ATM operation order exactly. Unlike
    // the finite rank common finish, this route has a separate precision
    // certificate and must not inherit its proof domain automatically.
    let w = mul(mul(s, s), Pair::from(0.125));
    let mut tail = ATM_SERIES[18].hi;
    for n in (3..18).rev() {
        tail = fma(tail, w.hi, ATM_SERIES[n].hi);
    }
    let mut P = Pair::from(tail);
    for n in (0..3).rev() {
        P = add(mul(P, w), ATM_SERIES[n]);
    }
    let price = mul(
        mul(s, P),
        Pair::new(
            f64::from_bits(0x3fd9884533d43651),
            -f64::from_bits(0x3c7cbc0d30ebfd15),
        ),
    );
    let correction = sub(p, price).value() / v;
    add(s, Pair::from(correction)).value()
}

#[cfg_attr(
    all(target_arch = "x86_64", not(target_feature = "fma")),
    inline(always)
)]
#[cfg_attr(not(all(target_arch = "x86_64", not(target_feature = "fma"))), inline)]
fn tiny_atm(b: f64) -> f64 {
    // For a = 0 and 1e-100 <= b <= 2^-28:
    // s = sqrt(8)*erfinv(b) = sqrt(2*pi)*b*(1 + pi*b^2/12 + O(b^4)).
    // The omitted (7*pi^2/480)*b^4 term is < 2^-114 relative.
    // Split sqrt(2*pi) into hi + lo so the final FMA rounds once to <= (0.5 + 2^-50) ULP.
    const SQRT_TAU_HI: f64 = f64::from_bits(0x40040d931ff62706);
    const SQRT_TAU_LO: f64 = -f64::from_bits(0x3caa6a0d6f814637);
    const CUBIC_COEFF: f64 = f64::from_bits(0x3fe4ffddeaa22dc8);
    fma(SQRT_TAU_HI, b, b * fma(b * b, CUBIC_COEFF, SQRT_TAU_LO))
}

#[inline]
pub(crate) fn solve(a: f64, b: f64) -> f64 {
    solve_with_upper(a, b, true)
}

pub(super) fn solve_with_upper(a: f64, b: f64, allow_wide_upper: bool) -> f64 {
    if !(a >= 0.0 && a <= 10.0 && a.is_finite() && b > 0.0 && b <= 1.0 && b.is_finite()) {
        return f64::NAN;
    }
    if a == 0.0 {
        if b < 1e-100 {
            return scaled_small(a, b);
        }
        let s = if b > f64::from_bits(0x3e30000000000000) {
            fma_kernel!(central::atm(b))
        } else {
            fma_kernel!(tiny_atm(b))
        };
        return if s > 0.0 && s < 1e300 { s } else { f64::NAN };
    }
    if a >= 1e-100 && b < a * f64::from_bits(0x3cb2200d83be3a2f) {
        let s = central::balanced(a, b);
        if positive(s) {
            return s;
        }
    }
    if a <= 0.45 && b < 0.26 {
        let s = fma_kernel!(central::deferred(a, b));
        if positive(s) {
            return s;
        }
    }
    if a <= 0.5 && b > 0.4 {
        let (s, terminal) = fma_kernel!(upper::small_upper(a, b));
        if terminal || positive(s) {
            return s;
        }
    }
    if a <= f64::from_bits(0x3e10000000000000) * b && b >= 1e-100 && b <= 0.75 {
        let s = near_atm(a, b);
        if positive(s) {
            return s;
        }
    }
    if b < a * 0.000134 {
        let s = wing_raw(a, b);
        if positive(s) {
            return s;
        }
    }
    // For validated 0.5<=a<=10, ln(2)>0.5 gives exp(-a/2)>=2^-a
    // >=2^-ceil(a). The normal dyadic floor is constructed exactly.
    if allow_wide_upper && a >= 0.5 && b > f64::from_bits((1022_u64 - a.ceil() as u64) << 52) {
        let (s, terminal) = fma_kernel!(upper::wide_upper(a, b));
        if terminal || positive(s) {
            return s;
        }
    }
    if a <= 1.6 && fma(0.5, a, b) <= f64::from_bits(0x3fe9884533d43651) {
        let s = small_rank(a, b);
        if positive(s) {
            return s;
        }
    }
    if a >= 0.0625 {
        let s = finite_rank(a, b);
        if positive(s) {
            return s;
        }
    }
    if a.max(b) < 1e-100 {
        return scaled_small(a, b);
    }
    // Preserve the archived final safety fallback, implemented entirely in Rust.
    let s = crate::experimental::lbr_fallback::solve(a, b);
    if s > 0.0 && s < 1e300 && s.is_finite() {
        s
    } else {
        f64::NAN
    }
}
#[inline]
fn positive(s: f64) -> bool {
    s > 0.0 && s.is_finite()
}
fn scaled_small(a: f64, b: f64) -> f64 {
    let e = ilogb(a.max(b));
    let shift = -40 - e;
    let result = solve(scalbn(a, shift), scalbn(b, shift));
    let s = scalbn(result, -shift);
    if positive(s) { s } else { f64::NAN }
}
#[inline]
fn ilogb(x: f64) -> i32 {
    let bits = x.to_bits();
    let exponent = ((bits >> 52) & 2047) as i32;
    if exponent == 0 {
        63 - bits.leading_zeros() as i32 - 1074
    } else {
        exponent - 1023
    }
}
#[inline]
fn scalbn(mut x: f64, mut e: i32) -> f64 {
    while e > 1023 {
        x *= f64::from_bits(2046u64 << 52);
        e -= 1023;
    }
    // Keep the intermediate normal, so a subnormal result is rounded only once.
    while e < -1022 {
        x *= f64::from_bits(54u64 << 52);
        e += 969;
    }
    x * f64::from_bits(((e + 1023) as u64) << 52)
}

#[cfg(test)]
mod tests {
    use super::solve;
    #[test]
    fn archived_cpp_branch_fixtures() {
        // Unchanged branches retain the archived C++/AVX2 regression anchors.
        // The upper inputs (0.2, 0.7) and (0.5, last beta) now match
        // the independent erfc roots in tests/experimental_market.rs.
        // The optimized central input is checked against an independent root below.
        let cases: &[(u64, u64, u64)] = &[
            (0x0000000000000000, 0x3fb999999999999a, 0x3fd015abc78e92d1),
            (0x0000000000000000, 0x3feccccccccccccd, 0x400a515209676abe),
            (0x0000000000000000, 0x3cd0000000000000, 0x3ce40d931ff62706),
            (0x0000000000000000, 0x0000000000000383, 0x00000000000008cd),
            (0x16687e92154ef7ac, 0x124212dd4de70913, 0x16364f16a8097a31),
            (0x3fb999999999999a, 0x39b4484bfeebc2a0, 0x3f82e778a810e85c),
            (0x3ff0000000000000, 0x3ddb7cdfd9d7bdbb, 0x3fc61cc36e0fd08a),
            (0x3fb999999999999a, 0x3fd3333333333333, 0x3fecd3902c5566af),
            (0x4000000000000000, 0x3f847ae147ae147b, 0x3ff0b6994bd2a0ab),
            (0x3fc999999999999a, 0x3fe6666666666666, 0x400444dcaef09558),
            (0x4000000000000000, 0x3fd6666666666666, 0x4012bb1c928d54ff),
            (0x3fe0000000000000, 0x3fe8ebef9eac820a, 0x40309b8b6eccb48c),
        ];
        for &(a, b, want) in cases {
            assert_eq!(
                solve(f64::from_bits(a), f64::from_bits(b)).to_bits(),
                want,
                "a={a:x}, b={b:x}"
            );
        }
    }
    #[test]
    fn central_archived_input_keeps_attainable_precision() {
        // Exact binary64 inputs, with an independent Black root and eta_J
        // agreeing at 160/240 digits via generate_adaptive_seed_seams.py::invert.
        let a = f64::from_bits(0x3fb999999999999a);
        let b = f64::from_bits(0x3fa999999999999a);
        let hi = f64::from_bits(0x3fcd6496956a4ac3);
        let lo = f64::from_bits(0x3c6eb51a9e3bf1b6);
        let eta = f64::from_bits(0x3cb9aa2c0dd715c2);
        let s = solve(a, b);
        let rho = (((s - hi) - lo).abs() / hi) / eta;
        assert!(s.is_finite() && s > 0.0 && rho < 1.0, "rho_J={rho}");
    }
    #[test]
    fn invalid_domain() {
        for (a, b) in [
            (-1.0, 0.1),
            (0.0, 0.0),
            (0.0, 1.0),
            (1.0, 1.0),
            (f64::NAN, 0.1),
            (1.0, f64::INFINITY),
        ] {
            assert!(solve(a, b).is_nan());
        }
    }

    #[test]
    fn conservative_preflight_seams_retain_attainable_precision() {
        // Reject thresholds, adjacent prices and the a=1 jump. The retained
        // historical outputs are reference anchors, not required output bits.
        // Independent Black roots and eta_J agree at 160/240 decimal digits;
        // see scripts/generate_adaptive_seed_seams.py::invert. Each correction
        // stores the high-precision root minus its historical anchor.
        let cases: &[(u64, u64, u64)] = &[
            (0x3fb999999999999a, 0x3f79999999999999, 0x3fb74aa89cb8b539),
            (0x3fb999999999999a, 0x3f7999999999999a, 0x3fb74aa89cb8b539),
            (0x3fb999999999999a, 0x3f7999999999999b, 0x3fb74aa89cb8b539),
            (0x3fb999999999999a, 0x3fc3333333333333, 0x3fdfbf7426673d98),
            (0x3fb999999999999a, 0x3fc3333333333334, 0x3fdfbf7426673d99),
            (0x3fb999999999999a, 0x3fc3333333333335, 0x3fdfbf7426673d9b),
            (0x3ff0000000000000, 0x3fcfffffffffffff, 0x3ffbc1183e525ee1),
            (0x3ff0000000000000, 0x3fd0000000000000, 0x3ffbc1183e525ee1),
            (0x3ff0000000000000, 0x3fd0000000000001, 0x3ffbc1183e525ee3),
            (0x3ff0000000000001, 0x3fbfffffffffffff, 0x3ff363b69fb0f1bf),
            (0x3ff0000000000001, 0x3fc0000000000000, 0x3ff363b69fb0f1c0),
            (0x3ff0000000000001, 0x3fc0000000000001, 0x3ff363b69fb0f1c0),
            (0x4014000000000000, 0x3f8fffffffffffff, 0x400539daf0082b98),
            (0x4014000000000000, 0x3f90000000000000, 0x400539daf0082b98),
            (0x4014000000000000, 0x3f90000000000001, 0x400539daf0082b99),
        ];
        // Root correction, eta_J (both encoded as binary64).
        let corrections: &[(u64, u64)] = &[
            (0xbc61b36975b0dc64, 0x3cb50ba378e54a32),
            (0xbc510a23f1b3675b, 0x3cb50ba378e54a32),
            (0x3c1528b07faea125, 0x3cb50ba378e54a32),
            (0x3c6818b23594cb0a, 0x3cbcc34e0871ec3c),
            (0x3c803b60b42fa9cc, 0x3cbcc34e0871ec3c),
            (0xbc663dac94177cac, 0x3cbcc34e0871ec3c),
            (0xbc6e44f7b265a44a, 0x3cb9f109ed6ec32f),
            (0x3c9eb4d7bb196026, 0x3cb9f109ed6ec32f),
            (0xbc9c503ae21a767b, 0x3cb9f109ed6ec330),
            (0x3ca27b92898d89c2, 0x3cb6fc8c09423134),
            (0xbc8433f32a1ad6fa, 0x3cb6fc8c09423134),
            (0x3c97c3c91aa19681, 0x3cb6fc8c09423134),
            (0x3cac4f81abe980a5, 0x3cb35c9b851805e8),
            (0x3cb29d74dee43753, 0x3cb35c9b851805e8),
            (0xbc91dc8c3cf36ab4, 0x3cb35c9b851805e8),
        ];
        assert_eq!(cases.len(), corrections.len());
        for (&(a, b, anchor), &(correction, eta)) in cases.iter().zip(corrections) {
            let s = solve(f64::from_bits(a), f64::from_bits(b));
            let hi = f64::from_bits(anchor);
            let lo = f64::from_bits(correction);
            let rho = (((s - hi) - lo).abs() / hi) / f64::from_bits(eta);
            assert!(
                s.is_finite() && s > 0.0 && rho < 1.0,
                "a={a:x}, b={b:x}, s={s:e}, rho_J={rho}"
            );
        }
    }

    #[test]
    fn fallback_keeps_attainable_accuracy_for_tiny_moneyness() {
        // Direct high-precision Black root from the FMA experiment. Sharing
        // the fused seed with raw LBR raised rho from 0.306 to 10.001 here.
        let a = f64::from_bits(0x2d4e4f223fe361d6);
        let b = f64::from_bits(0x2ca4bee704377548);
        let hi = f64::from_bits(0x2d37c1936defffbd);
        let lo = f64::from_bits(0xa9dfbacb310da52e);
        let eta = f64::from_bits(0x3cb1c62650f174c3);
        let s = crate::experimental::lbr_fallback::solve(a, b);
        let rho = ((s - hi) - lo).abs() / (hi * eta);
        assert!(rho < 1.0, "fallback rho={rho}");
    }
}
