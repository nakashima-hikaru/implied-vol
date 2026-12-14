#!/usr/bin/env python3
"""Regenerate the reference arrays in tests/experimental_market.rs (mpmath).

Use exact binary64 inputs and an independent erfc bisection, not the Rust
pricer or a Newton seed from the solver being tested.
"""
from math import inf, nextafter, ulp
from struct import pack, unpack
import sys

import mpmath as mp

U = ulp(0.0)
MARKET = [
    (100., 100., nextafter(100., 0.), 1.),
    (100., 102., nextafter(100., 0.), 1.),
    (100., 90., nextafter(100., 0.), 0.25),
    (3.893778608799509e155, 3.893778608799509e155, nextafter(3.893778608799509e155, 0.), 1.),
    (1.1076269834411833e-156, 1.496410029136736e-152, 1.1076269834411832e-156, 1.),
    (1., .3, nextafter(1.-.3, inf), 1.),
    (1., 1.e-12, nextafter(1.-1.e-12, inf), .1),
    (1., 1.2, .01, 0.5),
    (1., nextafter(1., inf), U, 1.),
    (nextafter(sys.float_info.max, 0.), sys.float_info.max, U, 1.),
    (1.e-300, 1.e300, 1.e-321, 1.),
    (1.e280, 1.e300, 1.e-321, 1.),
    (1.e308, 1.e308, 1.e-17, 1.e-100),
    (1.e308, 1.e308, 1.e-27, U),
    (1.e-315, 1.e308, 1.e-317, 1.),
    (2*U, sys.float_info.max, U, 1.),
    (3*U, 7*U, U, 1.),
    (5*U, 9*U, 4*U, 1.),
    (1., 1., 1.e-308, 1.),
    (1., nextafter(1., inf), 1.e-308, 1.),
    (1., 1.e110, .5, 1.),
]
NORMAL = [(nextafter(10., inf), U), (23., U), (1417., U), (1488., U),
          (1488.8801438427624, U), (100., nextafter(sys.float_info.min, 0.))]

# Adjacent representable quotes at the finite-rank finish and both quote joins.
# The normalized and market pairs are different mathematical problems.
ADJACENT_MARKET = [
    (2.4891031627707344e-172, 4.984442959517843e-170, 5.476026958095616e-173),
    (4.3692961884235957e43, 5.780195975504923e44, 9.612451614531907e42),
    (4.9927509924679224e138, 3.831725192546366e140, 2.4963754962339615e138),
    (2.1666352445159715e98, 5.1207561630650894e98, 1.6249764333869784e98),
    (1.9107332941739452e-128, 5.468174940144142e-128, 1.4330499706304587e-128),
    (9.321977067713025e142, 5.601440676645146e144, 6.991482800784768e142),
]
ADJACENT_NORMAL = [(5.299569369828006, 0.015546613933461349),
                   (2.58242074004418, 0.060486317130768845)]
NEAR_CAP = [(0.2, 0.7), (0.5, 0.7788007830714048),
            (0.4615852552011314, 0.7933868082592499),
            (0.4624075044501041, 0.7935777563133509),
            (2.7385874669967993, 0.2541178253245273),
            (1.289148459582132, 0.5248859753395696)]
LAST_QUOTE = [(0.495277785174138, 0.780641787923339),
              (0.3510547355914683, 0.8390144348835797),
              (2.0283204531884995, 0.3627068935776282),
              (7.611709063103209, 0.022240184104552887),
              (9.005186352965818, 0.01108022626898573)]


def root(quote, dps):
    with mp.workdps(dps):
        if len(quote) == 4:
            f, k, p, t = map(mp.mpf, quote)
            a = abs(mp.log(f/k))
            b = (p-max(f-k, 0))/min(f, k)
        else:
            a, b = map(mp.mpf, quote)
            b *= mp.exp(a/2)
            t = mp.mpf(1)
        assert 0 < b < 1
        if a == 0:
            # erf(s/sqrt(8)) = price / forward.
            return float(mp.erfinv(b) * mp.sqrt(8/t))
        lo, hi, sqrt2, ratio = mp.mpf(0), mp.mpf(128), mp.sqrt(2), mp.exp(a)
        for _ in range(192):
            s = (lo+hi)/2
            d = a/s
            price = (mp.erfc((d-s/2)/sqrt2)-ratio*mp.erfc((d+s/2)/sqrt2))/2
            if price < b:
                lo = s
            else:
                hi = s
        assert float(lo/mp.sqrt(t)) == float(hi/mp.sqrt(t))
        return float(lo/mp.sqrt(t))


def bits(value):
    return '0x%016x' % unpack('>Q', pack('>d', value))[0]


def verified(row):
    vol = root(row, 100)
    assert vol > 0 and vol == root(row, 180)
    return vol


for name, cases in (('MARKET', MARKET), ('NORMAL', NORMAL), ('NEAR_CAP', NEAR_CAP),
                    ('LAST_QUOTE', LAST_QUOTE), ('ADJACENT_MARKET', ADJACENT_MARKET),
                    ('ADJACENT_NORMAL', ADJACENT_NORMAL)):
    pair = name.startswith('ADJACENT')
    print(f'#[rustfmt::skip]\nconst {name}: &[[u64; {len(cases[0])+1+pair}]] = &[')
    for row in cases:
        if pair:
            expiry = (1.,) if len(row) == 3 else ()
            roots = [verified((*row[:-1], p, *expiry)) for p in (row[-1], nextafter(row[-1], inf))]
        else:
            roots = [verified(row)]
            if name == 'LAST_QUOTE':
                with mp.workdps(180):
                    assert row[1] < mp.exp(-mp.mpf(row[0])/2) < nextafter(row[1], inf)
        print('    ['+', '.join(map(bits, (*row, *roots)))+'],')
    print('];\n')
