//! Direct Black erfc inversion at 100 and 180 decimal digits, not round trips.
//! The market rows are [F, K, call price, T, annual volatility]; normalized
//! rows are [|log moneyness|, beta, total volatility]. See
//! scripts/generate_experimental_market.py for exact binary64 fixtures.
#![cfg(feature = "experimental")]

use implied_vol::solver::Experimental;
use implied_vol::{ImpliedBlackVolatility, ImpliedBlackVolatilityNormalised};

#[rustfmt::skip]
const MARKET: &[[u64; 5]] = &[
    [0x4059000000000000, 0x4059000000000000, 0x4058ffffffffffff, 0x3ff0000000000000, 0x403086a22da28110],
    [0x4059000000000000, 0x4059800000000000, 0x4058ffffffffffff, 0x3ff0000000000000, 0x4030873d02dc941a],
    [0x4059000000000000, 0x4056800000000000, 0x4058ffffffffffff, 0x3fd0000000000000, 0x40408369a78c9ea1],
    [0x603d0a8756910255, 0x603d0a8756910255, 0x603d0a8756910254, 0x3ff0000000000000, 0x40308fc724481926],
    [0x1f8e6a1f53750ba9, 0x2069145854a6044b, 0x1f8e6a1f53750ba8, 0x3ff0000000000000, 0x4031a32a308d9f96],
    [0x3ff0000000000000, 0x3fd3333333333333, 0x3fe6666666666667, 0x3ff0000000000000, 0x3fc3ed165ec1e1c9],
    [0x3ff0000000000000, 0x3d719799812dea11, 0x3fefffffffffdcd2, 0x3fb999999999999a, 0x402dde0ad62c396f],
    [0x3ff0000000000000, 0x3ff3333333333333, 0x3f847ae147ae147b, 0x3fe0000000000000, 0x3fcc1357a251472d],
    [0x3ff0000000000000, 0x3ff0000000000001, 0x0000000000000001, 0x3ff0000000000000, 0x3c5b6f169249e235],
    [0x7feffffffffffffe, 0x7fefffffffffffff, 0x0000000000000001, 0x3ff0000000000000, 0x3c4351d7255e014b],
    [0x01a56e1fc2f8f359, 0x7e37e43c8800759c, 0x00000000000000ca, 0x3ff0000000000000, 0x4045f6f72de6cbbc],
    [0x7a11a0fc668aac70, 0x7e37e43c8800759c, 0x00000000000000ca, 0x3ff0000000000000, 0x3febdf161b1ad341],
    [0x7fe1ccf385ebc8a0, 0x7fe1ccf385ebc8a0, 0x3c670ef54646d497, 0x2b2bff2ee48e0530, 0x06ebc572dc74a21e],
    [0x7fe1ccf385ebc8a0, 0x7fe1ccf385ebc8a0, 0x3a53ce9a36f23c10, 0x0000000000000001, 0x1c065038c64e193e],
    [0x000000000c1069cd, 0x7fe1ccf385ebc8a0, 0x00000000001ee257, 0x3ff0000000000000, 0x4049a71ec5cee5ea],
    [0x0000000000000002, 0x7fefffffffffffff, 0x0000000000000001, 0x3ff0000000000000, 0x404af7c4cefd763f],
    [0x0000000000000003, 0x0000000000000007, 0x0000000000000001, 0x3ff0000000000000, 0x3ff72e9ee7c7ed74],
    [0x0000000000000005, 0x0000000000000009, 0x0000000000000004, 0x3ff0000000000000, 0x4006f8880bcc199c],
    [0x3ff0000000000000, 0x3ff0000000000000, 0x000730d67819e8d2, 0x3ff0000000000000, 0x0012064bc6e34eeb],
    [0x3ff0000000000000, 0x3ff0000000000001, 0x000730d67819e8d2, 0x3ff0000000000000, 0x3c5c275d072281c3],
    [0x3ff0000000000000, 0x56c54a3047c694fe, 0x3fe0000000000000, 0x3ff0000000000000, 0x40368d2b2113d0bd],
];

#[rustfmt::skip]
const NORMAL: &[[u64; 3]] = &[
    [0x4024000000000001, 0x0000000000000001, 0x3fd0b1a552977872],
    [0x4037000000000000, 0x0000000000000001, 0x3fe3300967e07d05],
    [0x4096240000000000, 0x0000000000000001, 0x4046e07ca5aa450b],
    [0x4097400000000000, 0x0000000000000001, 0x404b7883530e59dd],
    [0x40974385446d71c3, 0x0000000000000001, 0x404f46b6bc31d1c1],
    [0x4059000000000000, 0x000fffffffffffff, 0x40056040257703ff],
];

#[rustfmt::skip]
const NEAR_CAP: &[[u64; 3]] = &[
    [0x3fc999999999999a, 0x3fe6666666666666, 0x400444dcaef09558],
    [0x3fe0000000000000, 0x3fe8ebef9eac820a, 0x40309b8b6eccb48c],
    [0x3fdd8a9ce1d9e62b, 0x3fe9636cbb51a442, 0x401bc4ddf9bb1464],
    [0x3fdd9815a5427167, 0x3fe964fd2dc65d63, 0x402b02e4473ccc3e],
    [0x4005e8a08bbfe4d4, 0x3fd0437769465df8, 0x401df9b728c6be6e],
    [0x3ff4a05a2299812b, 0x3fe0cbddac46ccea, 0x402b41e0545b6c50],
];

#[rustfmt::skip]
const LAST_QUOTE: &[[u64; 3]] = &[
    [0x3fdfb2a1987086f2, 0x3fe8fb047ca0b1d7, 0x403110571a14f373],
    [0x3fd677ae481e2983, 0x3fead934ccd64cfa, 0x403158bad5ac13d8],
    [0x40003a0012e20521, 0x3fd73696f97cc752, 0x403135c8143a69a7],
    [0x401e7263dc52c7c4, 0x3f96c6217d8b56e7, 0x4032314c85c84f66],
    [0x402202a7c920bf56, 0x3f86b13acba91c75, 0x4032eb93f11edb75],
];

#[rustfmt::skip]
const ADJACENT_MARKET: &[[u64; 5]] = &[
    [0x1c4ec8134852ca9d, 0x1cc8140579e997bc, 0x1c2b16775e5d5624, 0x400695dc24a0e7f6, 0x400695dc24a0e7f6],
    [0x48ff592131d2e98b, 0x4939eb56edd083e5, 0x48db961d3615c344, 0x3fff2503b06aec84, 0x3fff2503b06aec84],
    [0x5cbad521bd75764c, 0x5d2016919e2755c4, 0x5caad521bd75764d, 0x400a15377f5ae701, 0x400a15377f5ae701],
    [0x54595bd494d24cc5, 0x546df7976459871b, 0x545304df6f9db993, 0x40061362396ea6d1, 0x40061362396ea6d3],
    [0x256a7d39b0008901, 0x2582f3a967d14c01, 0x2563ddeb440066c0, 0x4006c9df0de76199, 0x4006c9df0de7619b],
    [0x5d9e93fc6274930d, 0x5dfcb59139777c19, 0x5d96eefd49d76e49, 0x400faa5cfc3c1f16, 0x400faa5cfc3c1f17],
];

#[rustfmt::skip]
const ADJACENT_NORMAL: &[[u64; 4]] = &[
    [0x401532c250192db0, 0x3f8fd6e7334314bf, 0x400695dc24a0e7f6, 0x400695dc24a0e7f7],
    [0x4004a8cc347803d5, 0x3faef81003dd4107, 0x3fff2503b06aec84, 0x3fff2503b06aec85],
];

fn market(f: f64, k: f64, p: f64, t: f64, call: bool) -> Option<f64> {
    ImpliedBlackVolatility::builder()
        .forward(f)
        .strike(k)
        .option_price(p)
        .expiry(t)
        .is_call(call)
        .build()?
        .calculate_with::<Experimental>()
}

fn normalized(x: f64, b: f64) -> Option<f64> {
    ImpliedBlackVolatilityNormalised::builder()
        .log_moneyness(x)
        .normalised_price(b)
        .build()?
        .calculate_with::<Experimental>()
}

#[test]
fn market_price_roots_and_call_put_duality() {
    for row in MARKET {
        let [f, k, p, t, root] = row.map(f64::from_bits);
        let s = market(f, k, p, t, true).expect("interior call");
        assert_eq!(market(k, f, p, t, false), Some(s));
        assert!(
            s > 0.0 && s.is_finite() && s.to_bits().abs_diff(root.to_bits()) <= 3,
            "F={f:e} K={k:e} p={p:e} t={t:e}: got {s:e}, expected {root:e}"
        );
    }
}

#[test]
fn large_moneyness_accepts_subnormal_quotes_below_the_mathematical_cap() {
    for row in NORMAL {
        let [a, b, root] = row.map(f64::from_bits);
        let s = normalized(a, b).expect("positive subnormal beta");
        assert_eq!(normalized(-a, b), Some(s));
        assert!(
            s.to_bits().abs_diff(root.to_bits()) <= 1,
            "a={a:e} b={b:e}: got {s:e}, expected {root:e}"
        );
    }
    // The exact cutoff -2 log(2^-1074) lies between two adjacent doubles.
    let last = f64::from_bits(0x4097_4385_446d_71c3);
    let unit = f64::from_bits(1);
    assert!(normalized(last, unit).is_some());
    assert_eq!(normalized(last.next_up(), unit), None);
    assert_eq!(normalized(1488., 2. * unit), None);
    assert_eq!(normalized(1489., unit), None);
    for a in [10.0001, 80., 1100., 1440.] {
        let mut prev = 0.;
        for i in 1..=128 {
            let s = normalized(a, f64::from_bits(i)).unwrap();
            assert!(s >= prev && s.is_finite());
            prev = s;
        }
    }
}

#[test]
fn adjacent_market_prices_across_the_join_and_cap() {
    for (f, k) in [
        (1.3_f64, 1.3_f64),
        (100., 102.),
        (1., 10.),
        (3.6687700140389763e-159, 5.6087656333675396e-158),
        (1e-300, 1e300),
        (1e200, 1e201),
        (20., 9.),
        (1., 0.3),
    ] {
        let half = f - 0.5 * f.min(k);
        let quarter = f - 0.25 * f.min(k);
        for (end, count) in [
            (half.to_bits() + 32, 64),
            (quarter.to_bits() + 32, 64),
            (f.to_bits() - 1, 32),
        ] {
            let mut prev = 0.;
            for i in end - count..=end {
                let p = f64::from_bits(i);
                let s = market(f, k, p, 1., true).unwrap();
                assert!(
                    s.is_finite() && s > 0.0 && s >= prev,
                    "F={f:e} K={k:e} p={p:e}: {prev:e} -> {s:e}"
                );
                prev = s;
            }
        }
        assert_eq!(market(f, k, f, 1., true), Some(f64::INFINITY));
        assert_eq!(market(f, k, f.next_up(), 1., true), None);
    }
}

#[test]
fn rounded_intrinsic_and_expiry_still_define_zero() {
    for (f, k) in [(1_f64, 0.3_f64), (1., 1e-12), (1., 1.)] {
        let p = f - k;
        assert_eq!(market(f, k, p, 1., true), Some(0.));
        assert_eq!(market(f, k, p, 0., true), Some(0.));
        assert_eq!(market(f, k, p.next_up(), 0., true), None);
        assert!(market(f, k, p.next_up(), 1., true).unwrap() > 0.);
        if p > 0. {
            assert_eq!(market(f, k, p.next_down(), 1., true), None);
        }
    }
}

#[test]
fn adjacent_central_and_join_quotes_do_not_reverse() {
    // At fixed a the normalized equation is strictly increasing. The
    // closest binary64 roots of the two archived pairs differ by one bit.
    for &[a, beta, lo, hi] in ADJACENT_NORMAL {
        let a = f64::from_bits(a);
        for (b, root) in [(beta, lo), (beta + 1, hi)] {
            let b = f64::from_bits(b);
            let got = normalized(a, b).expect("interior normalized quote");
            assert_eq!(normalized(-a, b), Some(got));
            assert_eq!(got.to_bits(), root);
        }
    }
    // Market coordinates can round differently. Check their own roots and
    // require nondecreasing values, not strict improvement at every tick.
    for &[f, k, price, lo, hi] in ADJACENT_MARKET {
        let (f, k) = (f64::from_bits(f), f64::from_bits(k));
        let mut previous = 0.0;
        for (p, root) in [(price, lo), (price + 1, hi)] {
            let p = f64::from_bits(p);
            let got = market(f, k, p, 1., true).expect("interior call");
            assert_eq!(market(k, f, p, 1., false), Some(got));
            assert!(
                got.to_bits().abs_diff(root) <= 1,
                "f={f:e}, k={k:e}, p={p:e}"
            );
            assert!(
                got >= previous,
                "f={f:e}, k={k:e}, p={p:e}: {previous:e} -> {got:e}"
            );
            previous = got;
        }
    }
}

#[test]
fn normalized_quotes_retain_the_gap_at_the_last_bit() {
    for row in NEAR_CAP.iter().chain(LAST_QUOTE) {
        let [a, b, root] = row.map(f64::from_bits);
        let s = normalized(a, b).expect("strictly below mathematical cap");
        assert_eq!(normalized(-a, b), Some(s));
        assert!(
            s.to_bits().abs_diff(root.to_bits()) <= 1,
            "a={a:e}, b={b:e}: {s:e} vs {root:e}"
        );
    }
    for row in LAST_QUOTE {
        let [a, b, _] = row.map(f64::from_bits);
        assert_eq!(normalized(a, b.next_up()), None);
        assert!(normalized(a, b.next_down()).unwrap() < normalized(a, b).unwrap());
    }
}

#[test]
fn tiny_atm_matches_multiprecision_and_is_monotone_across_seams() {
    // Independent 120-digit sqrt(8)*erfinv(b) roots for a = 0, b <= 2^-28.
    const CASES: &[(u64, u64)] = &[
        (0x3e28_9c3a_648a_46c4, 0x3e3e_d82a_39a0_53af),
        (0x3e30_0000_0000_0000, 0x3e44_0d93_1ff6_2706),
        (0x3e2f_ffff_ffff_ffff, 0x3e44_0d93_1ff6_2705),
        (0x3e20_0000_0000_0000, 0x3e34_0d93_1ff6_2706),
        (0x3d70_0000_0000_0000, 0x3d84_0d93_1ff6_2706),
        (0x358d_ee7a_4ad4_b81f, 0x35a2_c1be_edda_6584),
        (0x2b2b_ff2e_e48e_0530, 0x2b41_8b5d_b21b_9826),
        (0x2b2b_ff2e_e48e_052f, 0x2b41_8b5d_b21b_9826),
        (0x1668_7e92_154e_f7ac, 0x167e_b2fe_ad20_3a52),
        (0x0010_0000_0000_0000, 0x0024_0d93_1ff6_2706),
    ];
    for &(b_bits, want_bits) in CASES {
        let got = normalized(0.0, f64::from_bits(b_bits)).expect("tiny ATM");
        assert_eq!(got.to_bits(), want_bits, "b={b_bits:#018x}");
    }
    // Seam monotonicity around 2^-28, 1e-100, and MIN_POSITIVE.
    for center in [
        f64::from_bits(0x3e30_0000_0000_0000),
        1e-100,
        f64::MIN_POSITIVE,
    ] {
        let mut x = center;
        for _ in 0..64 {
            x = x.next_down();
        }
        let mut prev = normalized(0.0, x).expect("below seam");
        for _ in 0..128 {
            x = x.next_up();
            let cur = normalized(0.0, x).expect("across seam");
            assert!(cur >= prev, "reversal at {x:e}: {prev:e} -> {cur:e}");
            prev = cur;
        }
    }
}

#[test]
fn market_wide_upper_skip_is_monotone_across_half_cap_seam() {
    for &(f, k) in &[
        (100.0_f64, 170.0_f64),
        (170.0, 100.0),
        (1.0, 50.0),
        (50.0, 1.0),
        (1e-50, 1e-46),
        (1e100, 1e96),
    ] {
        let m = f.min(k);
        let intr = (f - k).max(0.0);
        let cap = f;
        // Walk across the half-cap seam and the 16*eps skip boundary.
        let offsets = [
            0.5 - 32.0 * f64::EPSILON,
            0.5,
            0.5 + 8.0 * f64::EPSILON,
            0.5 + 16.0 * f64::EPSILON,
            0.5 + 17.0 * f64::EPSILON,
            0.5 + 64.0 * f64::EPSILON,
            0.6,
        ];
        // Larger gap => smaller price => non-increasing volatility.
        let mut prev = f64::INFINITY;
        for &g in &offsets {
            let p = cap - g * m;
            if p <= intr || p >= cap {
                continue;
            }
            let got = market(f, k, p, 1.0, true).expect("interior quote");
            assert_eq!(market(k, f, p, 1.0, false), Some(got));
            assert!(
                got <= prev,
                "f={f:e}, k={k:e}, gap/m={g}: {prev:e} -> {got:e}"
            );
            prev = got;
        }
    }
}
