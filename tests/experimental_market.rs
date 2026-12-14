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
        let join = f - 0.25 * f.min(k);
        for (end, count) in [(join.to_bits() + 32, 64), (f.to_bits() - 1, 32)] {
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
