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


def restore_source(source):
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
