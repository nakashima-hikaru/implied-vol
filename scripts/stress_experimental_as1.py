"""Repeat AS1 adjacent-price sweeps through both public Experimental builders.

Run with --base ../previous --roots to compare *both* sides of every
previous reversal with the high-precision erfc equation. Requires mpmath.
These deterministic sweeps are not a proof of global monotonicity.
"""

import argparse
import math
import statistics
import subprocess
import tempfile
from pathlib import Path

import stress_experimental_market as market

SWEEP = r"""
use implied_vol::{solver::Experimental, ImpliedBlackVolatility as M,
                  ImpliedBlackVolatilityNormalised as N};

fn rng(mut x: u64) -> impl FnMut() -> f64 {
    move || {
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        (x >> 11) as f64 / (1_u64 << 53) as f64
    }
}

fn sweep(name: &str, a: f64, f: f64, k: f64, start: u64,
         pairs: u64, totals: &mut [u64; 2]) {
    let mut prev = 0.;
    for bits in start..=start+pairs {
        let b = f64::from_bits(bits);
        let vol = if f > 0. {
            M::builder().forward(f).strike(k).option_price(b).expiry(1.).is_call(true)
                .build().and_then(|v| v.calculate_with::<Experimental>())
        } else {
            N::builder().log_moneyness(a).normalised_price(b)
                .build().and_then(|v| v.calculate_with::<Experimental>())
        }.unwrap();
        assert!(vol > 0. && vol.is_finite());
        if vol < prev {
            eprintln!("{name} {a:e} {f:e} {k:e} {b:e}");
            totals[1] += 1;
        }
        prev = vol;
    }
    totals[0] += pairs;
}

// Reproduce the AS1 *locator*, not the inverse. This makes the sweep
// straddle a specific floating-point gate rather than an analytic proxy.
// All locator quotes are normal; the random sweeps cover subnormals.
fn locator(a: f64, b: f64) -> f64 {
    if a < 1e-100 || b >= a*f64::from_bits(0x3cb2200d83be3a2f) {return -1.;}
    let split = |x: f64| (f64::from_bits((x.to_bits() & 0x000fffffffffffff)
                         | 0x3fe0000000000000), (x.to_bits() >> 52) as i32 - 1022);
    let (ma, ea) = split(a);
    let (mb, eb) = split(b);
    let l0 = 2.*(((ea-eb) as f64*std::f64::consts::LN_2+(ma/mb).ln())
                  -f64::from_bits(0x3fed67f1c864beb5));
    if l0 <= 70. {return -1.;}
    let l = l0.ln(); let r = 1./l0; let aa = a*a/4.;
    let y0 = 9_f64.mul_add(l,-6.-aa).mul_add(r,(-3_f64).mul_add(l,l0));
    let c2 = 13.5f64.mul_add(l,-3_f64.mul_add(aa,45.)).mul_add(l,5_f64.mul_add(aa,39.));
    let h = c2.mul_add(r*r,y0).sqrt();
    h-a/(2.*h)
}

fn main() {
    let root_tau = std::f64::consts::TAU.sqrt();
    for (mode, n, kinds) in [
        ("broad",120000,"22pct rank small wing core upper large atm mkt22 mkt50 mktCore mkt75 mktUpper"),
        ("tail",110000,"wing wing8 wing20 wing40 nearL nearGuard d12 d20 dyadic smallA subn mktAS1"),
    ] {
        let mut totals = [0; 2];
        let mut u = rng(0x9ed4_b7fc_8a2e_d121);
        for kind in kinds.split_whitespace() {
            for _ in 0..n {
                let x = u();
                let (a,z) = match kind {
                    "22pct" | "mkt22" => (10.*x,0.22),
                    "rank" => (1.6+8.4*x,(-0.7-12.*u()).exp()),
                    "small" => (1.6*x,0.05+0.35*u()),
                    "wing" => (10.*x,(-16.-18.*u()).exp()),
                    "core" | "mktCore" => (10.*x,0.001+0.45*u()),
                    "upper" | "mktUpper" => (10.*x,0.6+0.399*u()),
                    "large" => (10.+1300.*x,0.001+0.998*u()),
                    "atm" => (0.,0.001+0.998*u()),
                    "mkt50" => (10.*x,0.5),
                    "mkt75" => (10.*x,0.75),
                    "wing8" => (10.*x,(-33.-8.*u()).exp()),
                    "wing20" => (10.*x,(-42.-158.*u()).exp()),
                    "wing40" => (10.*x,(-200.-495.*u()).exp()),
                    "nearL" => (10.*x,10.*x*f64::from_bits(0x3cb2200d83be3a2f)),
                    "nearGuard" => (10.*x,10.*x*(-35.-2.*u()).exp()/root_tau),
                    "d12" => (10.*x,10.*x*(-79.-6.*u()).exp()),
                    "d20" => (10.*x,10.*x*(-207.-6.*u()).exp()),
                    "dyadic" => (10.*x,2.0f64.powi(-55-(960.*u())as i32)),
                    "smallA" => {let a=(-224.*x).exp();(a,a*(-36.-420.*u()).exp())},
                    "subn" => (10.*x,f64::from_bits(16+(u()*4503599627370470.) as u64)),
                    "mktAS1" => (10.*x,(-38.-100.*u()).exp()),
                    _ => unreachable!(),
                };
                let f = (-660.+1310.*u()).exp();
                let k = f*a.min(10.).exp();
                let market = kind.starts_with("mkt");
                let price = if market {z*f} else if mode=="broad" || kind.starts_with("wing") {
                    z*(-0.5*a).exp()
                } else {z};
                if price.to_bits()<16 {continue;}
                sweep(mode, a, if market {f} else {0.}, k, price.to_bits()-4, 8, &mut totals);
            }
        }
        println!("{mode} {} pairs: {} declines", totals[0], totals[1]);
    }

    let mut u = rng(0xb59a_7abf_c7e0_ee92);
    for (name, guard, level) in [("entry",7.,70.),("rule12",12.,159.),("rule20",20.,418.)] {
        let mut totals = [0; 2];
        for i in 0..420000 {
            let a = match i%4 {
                0 => 10.*u(),
                1 => 8.2+1.8*u(),
                2 => (-230.*u()).exp(),
                _ if i<400 => f64::from_bits(10_f64.to_bits()-(i as u64)),
                _ => u(),
            };
            let start = a*(-0.5f64*level).exp()/root_tau;
            let mut lo = (start*(-18.0f64).exp()).to_bits();
            let mut hi = (start*4.).to_bits();
            assert!(locator(a,f64::from_bits(lo))>=guard && locator(a,f64::from_bits(hi))<guard);
            while hi-lo>1 {
                let mid=(hi+lo)>>1;
                if locator(a,f64::from_bits(mid))>=guard {lo=mid;} else {hi=mid;}
            }
            sweep(name,a,0.,0.,lo-33,66,&mut totals);
        }
        println!("{name} {} pairs: {} declines", totals[0], totals[1]);
    }
}
"""


def measure(root, path, label):
    original = market.PROBE
    market.PROBE = SWEEP
    try:
        exe = market.build(root, path / label)
    finally:
        market.PROBE = original
    print(label, flush=True)
    lines = subprocess.run([exe], text=True, check=True, stderr=subprocess.PIPE).stderr
    rows = {}
    for line in lines.splitlines():
        group, a, f, k, b = line.split()
        a, f, k, b = map(float, (a, f, k, b))
        name = group + ("-market" if f else "-normalised")
        for price in (math.nextafter(b, 0.0), b):
            rows.setdefault(name, []).append((f, k, price, 1.0) if f else (a, price))
    return rows


def compare(exes, name, rows, reversals):
    old, new = (market.call(exe, rows) for exe in exes)
    errors = [[], []]
    prev = None
    for j, (r, before, after) in enumerate(zip(rows, old, new)):
        exact = market.reference(r, after)
        if reversals and j % 2:
            assert (
                prev is not None and exact > prev and before < old[j - 1] and after >= new[j - 1]
            ), r
        prev = exact
        for readings, result in zip(errors, (before, after)):
            readings.append(float(abs(exact - result) / math.ulp(float(exact))))
    print(
        name,
        len(rows),
        "quotes;",
        sum(a != b for a, b in zip(old, new)),
        "changed; mean/p99/max ULP:",
        *(
            f"{statistics.mean(v):.6f}/{sorted(v)[int(0.99 * len(v))]:.6f}/{max(v):.6f}"
            for v in errors
        ),
        flush=True,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--base", type=Path)
    p.add_argument("--roots", action="store_true")
    args = p.parse_args()
    if args.roots and not args.base:
        p.error("--roots requires --base")
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        if args.base:
            prior = measure(args.base, tmp, "baseline")
        changed = measure(market.ROOT, tmp, "candidate")
        if args.roots:
            probes = [
                market.build(repo, tmp / f"probe{i}")
                for i, repo in enumerate([args.base, market.ROOT])
            ]
            for name, rows in prior.items():
                compare(probes, name, rows, True)
            for name, rows in market.density_cases(512):
                if name == "market-mixed":
                    compare(probes, name, rows, False)
        assert not changed, {k: v[:2] for k, v in changed.items()}


if __name__ == "__main__":
    main()
