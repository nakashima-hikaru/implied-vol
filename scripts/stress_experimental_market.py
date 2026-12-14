#!/usr/bin/env python3
"""Compare two local checkouts through public Experimental builders.

Example: python3 scripts/stress_experimental_market.py --base ../iv-base
Needs Cargo, rustc, and mpmath. Not a performance harness.
"""
import argparse
import json
import math
from pathlib import Path
import random
import shlex
import os
import subprocess as sp
import sys
import tempfile

import mpmath as mp

UNIT, TINY = math.ulp(0.), sys.float_info.min
ROOT = Path(__file__).resolve().parents[1]
PROBE = """
use implied_vol::{solver::Experimental, ImpliedBlackVolatilityNormalised as N,
                  ImpliedBlackVolatility as M};
use std::io::{self, BufRead, Write};
fn main() {
    let mut out = io::BufWriter::new(io::stdout().lock());
    for line in io::stdin().lock().lines() {
        let v: Vec<f64> = line.unwrap().split_whitespace().map(|x| x.parse().unwrap()).collect();
        let result = match v[..] {
            [x, b] => N::builder().log_moneyness(x).normalised_price(b).build()
                .and_then(|p| p.calculate_with::<Experimental>()),
            [f, k, p, t] => M::builder().forward(f).strike(k).option_price(p).expiry(t)
                .is_call(true).build().and_then(|p| p.calculate_with::<Experimental>()),
            _ => unreachable!(),
        };
        writeln!(out, "{}", result.unwrap_or(f64::NAN)).unwrap();
    }
}
"""


def build(checkout, path):
    flags = shlex.split(os.environ.get("RUSTFLAGS", ""))
    result = sp.check_output(["cargo", "build", "--locked", "--release", "--lib",
                              "--features", "experimental", "--message-format=json"],
                             cwd=checkout, text=True)
    libraries = {r["target"]["name"]: Path(f) for r in map(json.loads, result.splitlines())
                 if r["reason"] == "compiler-artifact" for f in r["filenames"] if f.endswith(".rlib")}
    sp.run(["rustc", "--edition", "2024", "-C", "opt-level=3", *flags,
            "--extern", f"implied_vol={libraries['implied_vol']}",
            "-L", f"dependency={libraries['fearless_simd'].parent}", "-o", path, "-"],
           input=PROBE, text=True, check=True)
    return path


def quotes(n):
    r = random.Random(111)
    exp, up, down = math.exp, lambda x: math.nextafter(x, math.inf), lambda x: math.nextafter(x, 0.)
    yield "cap", [(f := exp(r.uniform(-685, 685)), f*exp(r.uniform(0, 10)), down(f), 1) for _ in range(n)]
    yield "high", [(f := exp(r.uniform(-680, 680)), f*exp(r.uniform(0, 15)), f*(1-1e-8), 1) for _ in range(n)]
    yield "atm", [(f := exp(r.uniform(-680, 680)), f, down(f), 1) for _ in range(n)]
    yield "unit", [(r.uniform(10, 1488), UNIT) for _ in range(n)]
    yield "subnormal", [(r.uniform(10, 1416), UNIT*r.randrange(1, 2**52)) for _ in range(n)]
    yield "tiny", [(f := exp(r.uniform(-700, 690)), f*exp(r.uniform(0, 16)), UNIT, 1) for _ in range(n)]
    yield "adjacent", [(f := exp(r.uniform(-650, 700)), up(f), UNIT*r.randrange(1, 1000), 1) for _ in range(n)]
    fractions = [.01, .1, .5, .9, .999999999, 1-2**-52]
    yield "wide", [(f := exp(r.uniform(-700, 0)), exp(r.uniform(10, 700)), f*r.choice(fractions), 1)
                   for _ in range(n)]
    itm = []
    for _ in range(n):
        f = exp(r.uniform(-650, 650))
        k = f*exp(-r.uniform(1, 35))
        if up(f-k) < f:
            itm.append((f, k, up(f-k), 1))
    yield "itm", itm
    yield "small-units", [(f := r.randrange(2, 10000)*UNIT, f*r.randrange(1, 1000),
                           UNIT*r.randrange(1, int(f/UNIT)), 1) for _ in range(n)]
    yield "core", [(a := r.uniform(0, 10), exp(-.5*a-r.uniform(.000001, 40))) for _ in range(n)]
    yield "large", [(a := r.uniform(10, 1410), exp(r.uniform(-707, -.5*a-.000001))) for _ in range(n)]
    yield "central", [(r.uniform(0, .37), r.uniform(.001, .32)) for _ in range(n)]
    yield "micro", [(a := exp(r.uniform(-660, -5)), exp(r.uniform(-708, math.log(a)))) for _ in range(n)]


def reference(row, candidate):
    # Candidate starts Newton only. Require an independent high-precision
    # sign change in the original erfc equation on an extremely tight interval.
    with mp.workdps(95 if len(row) == 4 else max(85, int(-math.log10(row[0]))+75)):
        if len(row) == 4:
            f, k, p, t = map(mp.mpf, row)
            b = (p-max(f-k, 0))/min(f, k)
            a = abs(mp.log(f/k))
        else:
            a, b = map(mp.mpf, row)
            t = mp.mpf(1)
            b *= mp.exp(a/2)
        assert 0 < b < 1
        if not a:
            return mp.sqrt(8/t)*mp.erfinv(b)
        ratio, sqrt2 = mp.exp(a), mp.sqrt(2)

        def black(s):
            x = s/2-a/s
            return (mp.erfc(-x/sqrt2)-ratio*mp.erfc((s-x)/sqrt2))/2

        s = mp.mpf(candidate)*mp.sqrt(t)
        for _ in range(4):
            vega = mp.exp(-(s/2-a/s)**2/2)/mp.sqrt(2*mp.pi)
            step = (black(s)-b)/vega
            s -= step
            if abs(step) < s*mp.mpf('1e-44'):
                break
        eps = mp.mpf("1e-38")
        assert black(s*(1-eps)) < b < black(s*(1+eps)), row
        return s/mp.sqrt(t)


def call(exe, rows):
    data = "".join(" ".join(map(str, row))+"\n" for row in rows)
    out = sp.check_output([exe], input=data, text=True)
    values = list(map(float, out.splitlines()))
    assert len(values) == len(rows)
    return values


def adjacent_prices(programs, n, require_identical, audit_density=False):
    # Positive IEEE values sort by bit pattern. Track reversals separately
    # from domain failures: a formerly nonfinite output is not a monotone tie.
    r = random.Random(33)
    regions = [("join", .75), ("central", .22), ("upper", .8),
               ("underflow", TINY), ("cap", 1.), ("wide-midpoint", .5)]
    if audit_density:
        regions.append(("market-half", .5))  # Keep the original six streams intact.
    for name, scale in regions:
        rows = []
        for _ in range(n):
            f = math.exp(r.uniform(-4 if name == "underflow" else -690, 650))
            lo, hi = (10, 45) if name == "wide-midpoint" else (0, 10)
            k = f*math.exp(r.uniform(lo, hi))
            p = math.nextafter(f, 0.) if name == "cap" else f*scale
            if not 0 < p < f:
                continue
            for _ in range(4):
                p = math.nextafter(p, 0.)
            for _ in range(9):
                if 0 < p < f:
                    rows.append((f, k, p, 1))
                p = math.nextafter(p, math.inf)
        base_vols = None
        for tag, exe in zip(("base", "candidate"), programs):
            vols = call(exe, rows)
            if tag == "base" and require_identical:
                base_vols = vols
            if tag == "candidate":
                assert all(x > 0 and math.isfinite(x) for x in vols)
                if require_identical:
                    assert vols == base_vols, (name, "adjacent quote outputs changed")
            drops = [(x-y)/math.ulp(y) for a, b, x, y in zip(rows, rows[1:], vols, vols[1:])
                     if a[:2] == b[:2] and x > y and math.isfinite(x)]
            print(name, tag, len(rows), "reversals", len(drops), "worst ULP", max(drops, default=0))


def audit_roots(name, rows, old, new):
    """Use one independently bracketed root for each old/new pair."""
    errors = [[], []]
    with mp.workdps(65):
        for row, x, y in zip(rows, old, new):
            exact = reference(row, y)
            for dst, val in zip(errors, (x, y)):
                dst.append(float(abs(exact-val)/math.ulp(float(exact))))
    if rows:
        def summary(v):
            return "/".join(f"{x:.6g}" for x in (sum(v)/len(v), sorted(v)[int(.99*len(v))], max(v)))
        print(name, len(rows), "mean/p99/max ULP", summary(errors[0]), "->", summary(errors[1]),
              flush=True)
        if name.startswith("normalized["):
            # Regression threshold on the specified cap probes only. This
            # absolute-ULP test is not the conditioning-adjusted rho_J.
            assert max(errors[1]) <= 1.0, (name, max(errors[1]))


def density_cases(n):
    # Uniform log-moneyness on either side of the a=0.5 upper split.
    # Form interior quotes with an unrounded cap; the last admissible
    # beta can be either rounded_exp or rounded_exp.next_down().
    rng = random.Random(447345)
    for lo, hi in [(0.02, 0.5), (0.5, 10.)]:
        with mp.workdps(125):
            for band in ("mid", 10, 22, 35, 48, 53, "last"):
                rows = []
                for _ in range(n):
                    a = rng.uniform(lo, hi)
                    cap = mp.exp(-mp.mpf(a)/2)
                    if band == "mid":
                        b = float(cap*rng.uniform(.51, .9))
                    elif band == "last":
                        b = float(cap)
                    else:
                        b = float(cap*(1-mp.power(2, -band)*rng.uniform(.6, 1.4)))
                    if b >= cap:
                        b = math.nextafter(b, 0.)
                    rows.append((a, b))
                yield f"normalized[{lo},{hi}]-gap-{band}", rows

    # Probe the new exact-gap join, the old join and an independent mix.
    # These are original market inputs, not renormalized beta references.
    for name, scale in [("half", .5), ("three-quarters", .75), ("mixed", None)]:
        rows = []
        for _ in range(n):
            f = math.exp(rng.uniform(-660, 660))
            k = f*math.exp(rng.uniform(.01, 10.))
            rows.append((f, k, f*(scale or rng.uniform(.001, .999)), 1.))
        yield "market-"+name, rows


def compare(name, rows, programs, subset, require_identical, audit_density=False):
    old, new = (call(exe, rows) for exe in programs)
    counts = [[sum(math.isnan(x) for x in v), sum(math.isinf(x) for x in v),
               v.count(0.)] for v in (old, new)]
    changes = sum(x != y for x, y in zip(old, new))
    assert all(x > 0 and math.isfinite(x) for x in new), (name, counts)
    if audit_density and name in {"core", "central", "micro"}:
        changed = [(row, x, y) for row, x, y in zip(rows, old, new) if x != y]
        if changed:
            audit_roots(name+"-changed", *zip(*changed))
    elif require_identical or name in {"core", "large", "central", "micro"}:
        assert changes == 0, (name, changes)
    candidate_roots = call(programs[1], subset)
    if require_identical:
        assert all(x > 0 and math.isfinite(x) for x in candidate_roots)
        assert candidate_roots == call(programs[0], subset), (name, "reference subset changed")
    with mp.workdps(60):
        errors = []
        for row, vol in zip(subset, candidate_roots):
            root = reference(row, vol)
            errors.append(float(abs(root-vol)/math.ulp(float(root))))
    print(name, len(rows), *counts, changes, f"{max(errors):.4f}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--candidate", type=Path, default=ROOT)
    parser.add_argument("--samples", type=int, default=30000)
    parser.add_argument("--roots", type=int, default=200)
    parser.add_argument("--neighbors", type=int, default=0, help="extra adjacent-price groups per seam")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--audit-density", action="store_true",
                      help="audit changed controls, normalized cap branches and market joins")
    mode.add_argument("--require-identical", action="store_true",
                      help="require identical positive finite outputs on all grids, including adjacent quotes")
    args = parser.parse_args()
    if not __debug__ or not 0 < args.roots <= args.samples:
        parser.error("enable assertions and require 0 < roots <= samples")
    with tempfile.TemporaryDirectory() as scratch:
        programs = [build(src, Path(scratch)/name) for name, src in
                    [("base", args.base), ("candidate", args.candidate)]]
        # Separate random streams make the 200-root and full-grid samples
        # reproducible independently of one another.
        print("case size base[nan,inf,zero] candidate[nan,inf,zero] changed max_root_ulp")
        for (name, rows), (subset_name, subset) in zip(quotes(args.samples), quotes(args.roots)):
            assert name == subset_name
            compare(name, rows, programs, subset, args.require_identical, args.audit_density)
        if args.audit_density:
            for name, rows in density_cases(args.roots):
                old, new = (call(exe, rows) for exe in programs)
                assert all(x > 0 and math.isfinite(x) for x in new), name
                audit_roots(name, rows, old, new)
        if args.neighbors:
            adjacent_prices(programs, args.neighbors, args.require_identical, args.audit_density)


if __name__ == "__main__":
    main()
