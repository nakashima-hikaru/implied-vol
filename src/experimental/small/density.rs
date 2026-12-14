//! Compensated Gaussian density for the common and upper Black finishes.
//! An exp rounded to one f64 can move the last bit *against* an adjacent
//! price tick even if every subsequent operation is compensated.
//! scripts/verify_experimental_density.py checks the grid and error budget.
use super::{Pair, fma, scale};

// Leading double and rounded remainder of 2^(j/64) / sqrt(2*pi).
#[rustfmt::skip]
static GRID: [[f64; 2]; 64] = [
    [f64::from_bits(0x3fd9_8845_33d4_3651), f64::from_bits(0xbc7c_bc0d_30eb_fd15)],
    [f64::from_bits(0x3fd9_cf72_156b_8f49), f64::from_bits(0xbc65_8eb4_9050_4e99)],
    [f64::from_bits(0x3fda_1765_6095_254a), f64::from_bits(0xbc7c_6893_b491_66ce)],
    [f64::from_bits(0x3fda_6021_3e6c_093d), f64::from_bits(0x3c5c_05ad_b97e_5877)],
    [f64::from_bits(0x3fda_a9a7_de11_2a90), f64::from_bits(0x3c74_ebb2_93f7_964a)],
    [f64::from_bits(0x3fda_f3fb_74bc_2166), f64::from_bits(0x3c79_a6f4_f189_a38c)],
    [f64::from_bits(0x3fdb_3f1e_3dcc_279b), f64::from_bits(0xbc72_f905_9775_757a)],
    [f64::from_bits(0x3fdb_8b12_7ad9_4113), f64::from_bits(0x3be0_5503_e793_82eb)],
    [f64::from_bits(0x3fdb_d7da_73c5_93e6), f64::from_bits(0xbc4a_03a7_b365_6b3b)],
    [f64::from_bits(0x3fdc_2578_76ce_f0db), f64::from_bits(0x3c6b_99fc_12c4_ae36)],
    [f64::from_bits(0x3fdc_73ee_d8a0_8ccc), f64::from_bits(0xbc21_98a9_cf78_cd8f)],
    [f64::from_bits(0x3fdc_c33f_f464_eb6c), f64::from_bits(0x3c64_cf68_e196_b553)],
    [f64::from_bits(0x3fdd_136e_2bd7_fc06), f64::from_bits(0xbc61_3d95_8b0e_21e7)],
    [f64::from_bits(0x3fdd_647b_e759_68b3), f64::from_bits(0xbc75_96ca_5bcb_c15f)],
    [f64::from_bits(0x3fdd_b66b_95ff_189f), f64::from_bits(0x3c57_f364_4674_d510)],
    [f64::from_bits(0x3fde_093f_ada7_e5e7), f64::from_bits(0xbc5f_78c2_1b96_31e0)],
    [f64::from_bits(0x3fde_5cfa_ab0e_879a), f64::from_bits(0xbc79_43d4_814d_45a8)],
    [f64::from_bits(0x3fde_b19f_11dc_b079), f64::from_bits(0x3c74_af74_f312_2bf6)],
    [f64::from_bits(0x3fdf_072f_6cbe_6306), f64::from_bits(0xbc35_6183_7924_ddae)],
    [f64::from_bits(0x3fdf_5dae_4d75_7b6a), f64::from_bits(0x3c74_e7f1_3b00_801a)],
    [f64::from_bits(0x3fdf_b51e_4ced_6fe0), f64::from_bits(0x3c7e_caab_b112_3298)],
    [f64::from_bits(0x3fe0_06c1_05a7_a413), f64::from_bits(0xbc41_b472_22fc_d19f)],
    [f64::from_bits(0x3fe0_336e_180a_e64c), f64::from_bits(0x3c87_8be3_2a62_556c)],
    [f64::from_bits(0x3fe0_6097_b510_f6cc), f64::from_bits(0x3c76_50f1_6ec8_7f4d)],
    [f64::from_bits(0x3fe0_8e3f_37e7_b1e4), f64::from_bits(0x3c5e_7409_b4cd_8b3d)],
    [f64::from_bits(0x3fe0_bc65_ff84_c4e8), f64::from_bits(0x3c8a_8956_bd79_04df)],
    [f64::from_bits(0x3fe0_eb0d_6eb0_3821), f64::from_bits(0x3c71_99f5_2e3d_5627)],
    [f64::from_bits(0x3fe1_1a36_ec0f_161b), f64::from_bits(0x3c85_a40c_8171_0653)],
    [f64::from_bits(0x3fe1_49e3_e22e_30ae), f64::from_bits(0xbc6f_cda4_c68e_ce58)],
    [f64::from_bits(0x3fe1_7a15_bf8d_0404), f64::from_bits(0xbc8e_f6c3_3879_904c)],
    [f64::from_bits(0x3fe1_aacd_f6a8_b7fe), f64::from_bits(0x3c89_9ecf_0b6a_992a)],
    [f64::from_bits(0x3fe1_dc0d_fe07_4049), f64::from_bits(0x3c8b_4996_efc4_6084)],
    [f64::from_bits(0x3fe2_0dd7_5042_9b6d), f64::from_bits(0x3c61_ae3a_914f_ed80)],
    [f64::from_bits(0x3fe2_402b_6c14_313e), f64::from_bits(0x3c67_3bf4_67c6_328d)],
    [f64::from_bits(0x3fe2_730b_d460_50fe), f64::from_bits(0xbc8d_66ab_3c3d_8240)],
    [f64::from_bits(0x3fe2_a67a_1041_cf82), f64::from_bits(0x3c88_f292_4f96_ec73)],
    [f64::from_bits(0x3fe2_da77_ab15_c5c6), f64::from_bits(0x3c6c_de02_9a41_ff9c)],
    [f64::from_bits(0x3fe3_0f06_3487_702e), f64::from_bits(0x3c8f_cb13_3903_b9c7)],
    [f64::from_bits(0x3fe3_4427_409c_2ef0), f64::from_bits(0xbc5b_cd55_fdcc_3bf0)],
    [f64::from_bits(0x3fe3_79dc_67bf_a7e5), f64::from_bits(0xbc8d_9ee0_1321_8031)],
    [f64::from_bits(0x3fe3_b027_46d0_0a35), f64::from_bits(0x3c68_e72d_668e_24ca)],
    [f64::from_bits(0x3fe3_e709_7f2a_7433), f64::from_bits(0xbc8b_5eb3_25b0_39ec)],
    [f64::from_bits(0x3fe4_1e84_b6b7_7bbf), f64::from_bits(0x3c21_691f_3a72_f135)],
    [f64::from_bits(0x3fe4_569a_97f7_d9a6), f64::from_bits(0x3c8d_0014_718a_422e)],
    [f64::from_bits(0x3fe4_8f4c_d211_3849), f64::from_bits(0x3c80_b15e_1b64_9a7d)],
    [f64::from_bits(0x3fe4_c89d_18db_25fa), f64::from_bits(0x3c6b_d8b7_e0bd_c5e4)],
    [f64::from_bits(0x3fe5_028d_24ec_2b73), f64::from_bits(0x3c89_5b03_166e_7ad6)],
    [f64::from_bits(0x3fe5_3d1e_b3a7_06c9), f64::from_bits(0xbc8c_ecb8_0b64_1ec1)],
    [f64::from_bits(0x3fe5_7853_8748_0b39), f64::from_bits(0xbc55_574b_8fc6_7e27)],
    [f64::from_bits(0x3fe5_b42d_66f2_a64b), f64::from_bits(0x3c88_5c5b_101a_940b)],
    [f64::from_bits(0x3fe5_f0ae_1ebf_0a9a), f64::from_bits(0xbc83_4126_ec34_59bb)],
    [f64::from_bits(0x3fe6_2dd7_7fc8_00b6), f64::from_bits(0x3c72_524a_24df_2bbd)],
    [f64::from_bits(0x3fe6_6bab_6038_de94), f64::from_bits(0x3c73_aa37_e32e_9bc6)],
    [f64::from_bits(0x3fe6_aa2b_9b5b_a5e0), f64::from_bits(0x3c81_0ef7_cdcb_4d77)],
    [f64::from_bits(0x3fe6_e95a_11a7_49b4), f64::from_bits(0xbc8d_0ef3_6024_ec7e)],
    [f64::from_bits(0x3fe7_2938_a8ce_1c10), f64::from_bits(0x3c82_21b8_2609_3240)],
    [f64::from_bits(0x3fe7_69c9_4bcc_6397), f64::from_bits(0xbc70_5527_d1a4_3038)],
    [f64::from_bits(0x3fe7_ab0d_eaf7_19e3), f64::from_bits(0xbc45_dc42_39e6_1436)],
    [f64::from_bits(0x3fe7_ed08_7c0a_d302), f64::from_bits(0x3c85_d552_0ed9_37dd)],
    [f64::from_bits(0x3fe8_2fba_fa3a_ce78), f64::from_bits(0xbc7c_1103_268e_d526)],
    [f64::from_bits(0x3fe8_7327_6640_323e), f64::from_bits(0x3c7e_0e14_291b_cd09)],
    [f64::from_bits(0x3fe8_b74f_c669_7041), f64::from_bits(0xbc69_6db2_4e63_1246)],
    [f64::from_bits(0x3fe8_fc36_26a9_d6bf), f64::from_bits(0xbc73_ed6c_b2c7_de02)],
    [f64::from_bits(0x3fe9_41dc_98a9_4c12), f64::from_bits(0xbc81_e713_6335_649e)],
];

const INV_STEP: f64 = f64::from_bits(0x4057_1547_652b_82fe);
const STEP: f64 = f64::from_bits(0x3f86_2e42_fefa_39ef);
const STEP_LOW: f64 = f64::from_bits(0x3c1a_bc9e_3b39_803f);

// Return the unnormalized twofold significand and exact binary scale.
// The guarded callers have -128 <= x.hi <= 0, |x.lo| <= 2^-36.
#[inline(always)]
pub(super) fn parts(x: Pair) -> (Pair, f64) {
    // ULP(SHIFT) = 1. The single FMA rounds to SHIFT + k, and the
    // low word is k in two's complement, including for negative k.
    // Euclidean quotient/remainder split the exponent from the grid.
    const SHIFT: f64 = 6_755_399_441_055_744.0; // 1.5 * 2^52
    let tag = fma(x.hi, INV_STEP, SHIFT);
    let k = tag - SHIFT;
    let index = tag.to_bits() as i32;
    let exp2 = f64::from_bits(((1023 + (index >> 6)) as u64) << 52);
    let [high, low] = GRID[(index as usize) & 63];
    let r = fma(-k, STEP, x.hi) + fma(-k, STEP_LOW, x.lo);
    // |r| < 0.0055. Evaluate expm1(r) through degree six, keeping
    // the constant term outside the polynomial until renormalization.
    let rr = r * r;
    let a = fma(r, 1.0 / 6.0, 0.5);
    let b = fma(r, 1.0 / 120.0, 1.0 / 24.0);
    let p = fma(rr, fma(rr, 1.0 / 720.0, b), a);
    let delta = fma(rr, p, r);
    (Pair::new(high, fma(high, delta, low)), exp2)
}

#[inline(always)]
pub(super) fn scaled_vega(x: Pair, s: f64) -> Pair {
    let (v, exp2) = parts(x);
    scale(v, s * exp2)
}

// Undo the Gaussian normalization in twofold precision. The low
// constant is sqrt(2*pi)/S - 1; folding it into the low component
// costs one FMA rather than an extra twofold product.
#[inline(always)]
pub(super) fn cap(a: f64) -> Pair {
    const S: f64 = f64::from_bits(0x4004_0d93_1ff6_2706);
    const REL: f64 = f64::from_bits(0xbc95_1356_57ac_0d8c);
    let p = scaled_vega(Pair::from(-0.5 * a), S);
    Pair::new(p.hi, fma(p.hi, REL, p.lo))
}
