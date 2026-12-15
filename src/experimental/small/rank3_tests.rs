//! Bit-for-bit comparison with the preceding SIMD factor layout.
use super::*;

// Frozen evaluator from before rank-three x/y repacking. Each live
// factor must retain its own fused Horner chain and scalar sum order.
fn original_layout<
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
    let half = LANES / 2;
    let mut values = [0.0; 8];
    for k in (0..LANES).step_by(2) {
        let z = F64x2::splat(if k < half { x } else { y });
        let n = if k < half { X_DEGREE } else { Y_DEGREE };
        let mut v = F64x2::new(c[n * LANES + k], c[n * LANES + k + 1]);
        for j in (0..n).rev() {
            v = v.mul_add(z, F64x2::new(c[j * LANES + k], c[j * LANES + k + 1]));
        }
        values[k..k + 2].copy_from_slice(&v.to_array());
    }
    let mut result = values[0] * values[half];
    for k in 1..rank {
        result = fma(values[k], values[half + k], result);
    }
    result
}

fn unpack_original<
    const X_DEGREE: usize,
    const Y_DEGREE: usize,
    const OLD_LANES: usize,
    const OLD_LENGTH: usize,
>(
    packed: &[f64],
    rank: usize,
) -> [f64; OLD_LENGTH] {
    let old_half = OLD_LANES / 2;
    let mut out = [0.0; OLD_LENGTH];
    let mut src = 0;
    for (j, slot) in out.iter_mut().enumerate() {
        let keep = (j % old_half) < rank && (j % OLD_LANES < old_half || j / OLD_LANES <= Y_DEGREE);
        if keep {
            *slot = packed[src];
            src += 1;
        }
    }
    assert_eq!(src, packed.len());
    out
}

fn check_table<
    const X_DEGREE: usize,
    const Y_DEGREE: usize,
    const OLD_LANES: usize,
    const OLD_LENGTH: usize,
>(
    table: (&[f64], usize),
) {
    let (packed, rank) = table;
    let padded = unpack_original::<X_DEGREE, Y_DEGREE, OLD_LANES, OLD_LENGTH>(packed, rank);
    let inputs = [
        -1.0,
        -0.999_999_999_999_999_9,
        -0.75,
        -0.5,
        -0.1,
        -f64::EPSILON,
        -0.0,
        0.0,
        f64::EPSILON,
        0.1,
        0.5,
        0.75,
        0.999_999_999_999_999_9,
        1.0,
    ];
    for &x in &inputs {
        for &y in &inputs {
            let got = if X_DEGREE == 8 {
                rank_seed::<8>(table, x, y)
            } else {
                adaptive_rank_seed(table, [X_DEGREE as u8, Y_DEGREE as u8], x, y)
            };
            let expected =
                original_layout::<X_DEGREE, Y_DEGREE, OLD_LANES, OLD_LENGTH>(&padded, rank, x, y);
            assert_eq!(
                got.to_bits(),
                expected.to_bits(),
                "rank={rank}, degrees={X_DEGREE}/{Y_DEGREE}, x={x}, y={y}"
            );
        }
    }
}

#[test]
fn all_rank_seed_tables_preserve_original_bits() {
    for (index, &table) in small_lr.iter().enumerate() {
        match (table.1 <= 2, SMALL_RANK_DEGREES[index]) {
            (true, [6, 5]) => check_table::<6, 5, 4, 28>(table),
            (false, [6, 5]) => check_table::<6, 5, 8, 56>(table),
            (false, [7, 5]) => check_table::<7, 5, 8, 64>(table),
            other => panic!("unexpected small shape: {other:?}"),
        }
    }
    for (index, &table) in core_lr.iter().enumerate() {
        match (table.1 <= 2, CORE_RANK_DEGREES[index]) {
            (false, [6, 5]) => check_table::<6, 5, 8, 56>(table),
            (false, [6, 6]) => check_table::<6, 6, 8, 56>(table),
            (false, [7, 5]) => check_table::<7, 5, 8, 64>(table),
            (false, [7, 6]) => check_table::<7, 6, 8, 64>(table),
            other => panic!("unexpected core shape: {other:?}"),
        }
    }
    for &table in &factors {
        if table.1 <= 2 {
            check_table::<8, 8, 4, 36>(table);
        } else {
            check_table::<8, 8, 8, 72>(table);
        }
    }
}
