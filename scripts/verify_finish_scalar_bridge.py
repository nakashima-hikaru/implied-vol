#!/usr/bin/env python3
"""Verify that the optimized Experimental common-finish source is narrowly scoped.

The inverse source bridge restores the *entire* reviewed small.rs before
optimization. Only exact, enumerated snippet replacements are permitted.
This verifies source provenance, NOT by itself a floating-point rounding
theorem or re-issuance of the inherited conditional precision certificate.
"""
import argparse
import hashlib
import json
from pathlib import Path

from experimental_dispatch import restore_small

PINNED_MAIN = "c6bb0c1313ac4dc3a23e18ac4752ac21fc87e46f"
PINNED_SMALL_GIT_BLOB = "6a6c5e55719c64de2134d8803482a892c02eb638"


def replace_once(source, old, new, name):
    occurrences = source.count(old)
    if occurrences != 1:
        raise ValueError(f"{name}: expected exactly one source occurrence, got {occurrences}")
    return source.replace(old, new, 1)


FASTSUM_EDITS = (
    (
        '',
        'pub(super) use upper::market_upper;\n',
    ),
    (
        '',
        '''// FastTwoSum after selecting the larger magnitude. There is no
// assumption on operand order, including after cancellation or underflow.
#[inline]
fn sum_error(a: f64, b: f64, sum: f64) -> f64 {
    if a.abs() >= b.abs() {
        (a - sum) + b
    } else {
        (b - sum) + a
    }
}
''',
    ),
    (
        '''    let z = s - a.hi;
    let e = ((a.hi - (s - z)) + (b.hi - z)) + (a.lo + b.lo);
''',
        '    let e = sum_error(a.hi, b.hi, s) + (a.lo + b.lo);\n',
    ),
    (
        '',
        '''// The TwoSum residual already rounds back to the same high component.
// Adding +0.0 reproduces the old second pass's signed-zero convention.
#[inline]
fn renormalize(hi: f64, lo: f64) -> Pair {
    let s = hi + lo;
    Pair::new(s + 0.0, sum_error(hi, lo, s))
}
''',
    ),
    (
        '    add(Pair::from(h), Pair::from(l + a.lo * b.lo))\n',
        '    renormalize(h, l + a.lo * b.lo)\n',
    ),
    (
        '    add(Pair::from(h), Pair::from((r.hi + r.lo) / b.hi))\n',
        '    renormalize(h, (r.hi + r.lo) / b.hi)\n',
    ),
    (
        '    add(Pair::from(hi), Pair::from(lo))\n',
        '    renormalize(hi, lo)\n',
    ),
    (
        '''        let z = sm - prod;
        err += ((prod - (sm - z)) + (c[i] - z)) + cl[i];
''',
        '''        // Here h >= 0. Coefficient dominance in these three stages
        // is checked by scripts/verify_experimental_fastsum.py.
        err += (prod - (sm - c[i])) + cl[i];
''',
    ),
    (
        '''        let z = sm - prod;
        let err = err + (((prod - (sm - z)) + (c - z)) + cl);
''',
        '''        // In the first seven rows the dominance bound can fail.
        let es = if kx >= 7 && ky >= 7 {
            prod - (sm - c)
        } else {
            let z = sm - prod;
            (prod - (sm - z)) + (c - z)
        };
        let err = err + (es + cl);
''',
    ),
    (
        '    let exp_pair = add(Pair::from(ev), Pair::from(ev * exponent.lo));\n',
        '    let exp_pair = renormalize(ev, ev * exponent.lo);\n',
    ),
)


# A numerical change, not a bit-equivalence claim. Reconstruct the old
# factor literally for the archived scalar proof. The live factor has its
# own rational error ledger in verify_experimental_density.py.
DENSITY_EDITS = (
    ('''    if a >= 0.5 && b > f64::from_bits((1022_u64 - a.ceil() as u64) << 52) {
        let cap = (-a / 2.0).exp();
        if b > 0.5 * cap {
            let (s, terminal) = fma_kernel!(upper::wide_upper(a, b, cap));
            if terminal || positive(s) {
                return s;
            }
            let s = upper::shared(a, b, cap);
            if positive(s) {
                return s;
            }
        }
    }
''',
     '''    if a >= 0.5 && b > f64::from_bits((1022_u64 - a.ceil() as u64) << 52) {
        let (s, terminal) = fma_kernel!(upper::wide_upper(a, b));
        if terminal || positive(s) {
            return s;
        }
    }
'''),
    ('', 'mod density;\n'),
    ('''    let ev = exponent.hi.exp();
    // Since the other high factor is exactly one and ev is finite and
    // positive, the generic twofold product reduces to this TwoSum.
    // Its coefficient rounding matches the old FMA with a zero addend.
    let exp_pair = renormalize(ev, ev * exponent.lo);
    let v = mul(
        exp_pair,
        Pair::new(
            f64::from_bits(0x3fd9884533d43651),
            -f64::from_bits(0x3c7cbc0d30ebfd15),
        ),
    );
    let sv = scale(v, s);
''', '    let sv = density::scaled_vega(exponent, s);\n'),
    ('', '''        // The upper inputs (0.2, 0.7) and (0.5, last beta) now match
        // the independent erfc roots in tests/experimental_market.rs.
'''),
    ('0x400444dcaef09557', '0x400444dcaef09558'),
    ('0x40309ba6b580a27b', '0x40309b8b6eccb48c'),
)


# Reviewed packed-seed layout, tiny-ATM inverse series, and market wide-upper
# skip. Packed low-rank seed evaluation is bit-identical to the padded layout
# (tested across all 40 tables in rank3_tests.rs); tiny_atm and the market skip
# guard have independent rational error ledgers in verify_finish_transfer.py.
PACK_AND_TINY_ATM_EDITS = (
    ('''fn rank_seed<const DEGREE: usize>(t: (&[f64], usize), x: f64, y: f64) -> f64 {
    // The upper-gap tables retain their original degree-eight factors.
    const { assert!(DEGREE == 8) };
    let (c, rank) = t;
    if rank <= 2 {
        rank_seed_shape::<8, 8, 4, 36>(
            c.first_chunk::<36>().expect("rank coefficients"),
            rank,
            x,
            y,
        )
    } else {
        rank_seed_shape::<8, 8, 8, 72>(
            c.first_chunk::<72>().expect("rank coefficients"),
            rank,
            x,
            y,
        )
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
    // Generated per-table degrees select fixed Horner chains and array sizes.
    let (c, rank) = t;
    match (rank <= 2, degrees) {
        (true, [6, 5]) => rank_seed_shape::<6, 5, 4, 28>(
            c.first_chunk::<28>().expect("rank coefficients"),
            rank,
            x,
            y,
        ),
        (false, [6, 5]) => rank_seed_shape::<6, 5, 8, 56>(
            c.first_chunk::<56>().expect("rank coefficients"),
            rank,
            x,
            y,
        ),
        (false, [6, 6]) => rank_seed_shape::<6, 6, 8, 56>(
            c.first_chunk::<56>().expect("rank coefficients"),
            rank,
            x,
            y,
        ),
        (false, [7, 5]) => rank_seed_shape::<7, 5, 8, 64>(
            c.first_chunk::<64>().expect("rank coefficients"),
            rank,
            x,
            y,
        ),
        (false, [7, 6]) => rank_seed_shape::<7, 6, 8, 64>(
            c.first_chunk::<64>().expect("rank coefficients"),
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
        assert!(X_DEGREE >= Y_DEGREE);
        assert!(LENGTH == (X_DEGREE + 1) * LANES);
    }
    let half = LANES / 2;
    assert!(rank <= half, "rank factors");
    let mut values = [0.0; 8];
    if rank == 3 && LANES == 8 {
        // Evaluate the two live paired factors with the original SIMD Horner
        // chains. The third x/y factors use independent scalar fused chains;
        // the fourth pair is dead for rank three and need not be evaluated.
        for k in [0, half] {
            let z = F64x2::splat(if k == 0 { x } else { y });
            let n = if k == 0 { X_DEGREE } else { Y_DEGREE };
            let mut v = F64x2::new(c[n * LANES + k], c[n * LANES + k + 1]);
            for j in (0..n).rev() {
                v = v.mul_add(z, F64x2::new(c[j * LANES + k], c[j * LANES + k + 1]));
            }
            values[k..k + 2].copy_from_slice(&v.to_array());
        }
        let mut last_x = c[X_DEGREE * LANES + 2];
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
        // Rank-two tables already use four lanes. Full-rank tables retain
        // the original degree-specific two-lane Horner evaluations.
        for k in (0..LANES).step_by(2) {
            let z = F64x2::splat(if k < half { x } else { y });
            let n = if k < half { X_DEGREE } else { Y_DEGREE };
            let mut v = F64x2::new(c[n * LANES + k], c[n * LANES + k + 1]);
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
}''',
     '''fn rank_seed<const DEGREE: usize>(t: (&[f64], usize), x: f64, y: f64) -> f64 {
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
}'''),
    ('''pub(crate) fn solve(a: f64, b: f64) -> f64 {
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
            f64::from_bits(0x4006a09e667f3bcd) * crate::experimental::math::erfinv(b)
        };
        return if s > 0.0 && s < 1e300 { s } else { f64::NAN };
    }''',
     '''#[cfg_attr(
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
    }'''),
    ('    if a >= 0.5 && b > f64::from_bits((1022_u64 - a.ceil() as u64) << 52) {',
     '    if allow_wide_upper && a >= 0.5 && b > f64::from_bits((1022_u64 - a.ceil() as u64) << 52) {'),
)


def restore_source(source):
    for old, new in PACK_AND_TINY_ATM_EDITS:
        source = replace_once(source, new, old, "packed seeds, tiny ATM, and market skip")
    for old, new in DENSITY_EDITS:
        source = replace_once(source, new, old, "Gaussian factor and independent upper roots")
    source = restore_small(source)
    # This also binds the temporary quantities and row test, not merely
    # which functions call an otherwise unverified helper.
    for old, new in FASTSUM_EDITS:
        source = replace_once(source, new, old, "FastTwoSum and market export")
    source = replace_once(
        source,
        "#[cfg(test)]\nmod finish_optimization_tests;\n",
        "",
        "test module",
    )
    scale_optimized = """#[inline]
fn scale(a: Pair, b: f64) -> Pair {
    // Specialized multiplication by a scalar: the second low component
    // is exactly zero. The two live FMA operations retain their original
    // order, as does the final Pair normalization.
    let hi = a.hi * b;
    let lo = fma(a.hi, b, -hi);
    let lo = fma(a.lo, b, lo);
    add(Pair::from(hi), Pair::from(lo))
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

"""
    scale_original = """#[inline]
fn scale(a: Pair, b: f64) -> Pair {
    mul(a, Pair::from(b))
}

"""
    source = replace_once(source, scale_optimized, scale_original, "scalar scaling and square")
    source = replace_once(
        source,
        """    div(
        dual_mills(sub(h, t), add(h, t), false),
        Pair::from(2.0 * t.hi),
    )""",
        """    div(dual_mills(sub(h, t), add(h, t), false), scale(t, 2.0))""",
        "exact doubling of positive t",
    )
    source = replace_once(source,
        """    // Preserve the original near-ATM operation order exactly. Unlike
    // the finite rank common finish, this route has a separate precision
    // certificate and must not inherit its proof domain automatically.
    let w = mul(mul(s, s), Pair::from(0.125));""",
        """    let w = scale(mul(s, s), 0.125);""",
        "near ATM old generic scalar operation")
    source = replace_once(source,
                          "    let tt = square_scalar(t.hi);",
                          "    let tt = mul(t, t);",
                          "normal square specialization")
    source = replace_once(source,
                          "    let exponent = scale_negative_half(add(hh, tt));",
                          "    let exponent = scale(add(hh, tt), -0.5);",
                          "exact normalized half scaling")
    source = replace_once(source,
        """    // Since the other high factor is exactly one and ev is finite and
    // positive, the generic twofold product reduces to this TwoSum.
    // Its coefficient rounding matches the old FMA with a zero addend.
    let exp_pair = add(Pair::from(ev), Pair::from(ev * exponent.lo));
    let v = mul(
        exp_pair,""",
        """    let v = mul(
        mul(Pair::from(ev), Pair::new(1.0, exponent.lo)),""",
        "unit-high exponential product")
    return source


def git_blob_sha(data):
    return hashlib.sha1(b"blob " + str(len(data)).encode("ascii") + b"\0" + data).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path(__file__).resolve().parents[1] /
                        "src/experimental/small.rs")
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    optimized = args.source.read_text()
    restored = restore_source(optimized).encode()
    got = git_blob_sha(restored)
    if got != PINNED_SMALL_GIT_BLOB:
        raise ValueError(f"original source bridge hash mismatch: {got}")
    if args.baseline is not None and args.baseline.read_bytes() != restored:
        raise ValueError("restored source differs from pinned baseline file")
    report = {
        "result": "exact original source reconstructed",
        "pinned_main_commit": PINNED_MAIN,
        "pinned_small_blob": PINNED_SMALL_GIT_BLOB,
        "restored_blob": got,
        "optimized_sha256": hashlib.sha256(optimized.encode()).hexdigest(),
        "restored_sha256": hashlib.sha256(restored).hexdigest(),
        "limitations": [
            "The bridge does not prove arithmetic equivalence.",
            "Full continuous-source numerical certificate requalification remains necessary.",
        ],
    }
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
