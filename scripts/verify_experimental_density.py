#!/usr/bin/env python3
"""Rational ledger for Experimental's new Gaussian factor, not the inverse.

Assume binary64 round-to-nearest, gradual underflow, explicit fused mul_add
and the inherited compensated geometry / scale contracts. All inequalities
use Fractions; floats are used only for reading binary64 or for reporting.
"""
from fractions import Fraction as F
from hashlib import sha256
from math import factorial
from pathlib import Path
import json
import re
import struct

U, EPS = F(1, 2**53), F(1, 2**103)
# Covers half a subnormal ulp even relative to 2^-540.
TINY = U**4


def constants(source):
    words = re.findall(r'f64::from_bits\((0x[0-9a-f_]+)\)', source)
    nums = [F(struct.unpack('>d', int(w, 16).to_bytes(8, 'big'))[0]) for w in words]
    assert len(nums) == 2*64+5
    inv, step, low, sqrt_tau, rel = nums[-5:]
    assert 92 < inv < 93 and sqrt_tau > 0

    # Machin's formula, bounding the two arctangents by consecutive sums.
    def atan(q):
        return sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(40))
    tau = 32*atan(5) - 8*atan(239)
    lower = tau - F(8, 81*239**81)
    upper = tau + F(32, 81*5**81)
    assert abs(rel) <= U
    assert upper*(1-EPS)**2 < (sqrt_tau*(1+rel))**2 < lower*(1+EPS)**2
    # (2^(j/64)/sqrt(2*pi))^64 * (2*pi)^32 = 2^j. No exp oracle.
    for j in range(64):
        h, l = nums[2*j:2*j+2]
        assert F(1, 3) < h < 1 and abs(l) <= h*U
        assert (h+l-h*EPS)**64*upper**32 < 2**j < (h+l+h*EPS)**64*lower**32

    # 2 atanh(1/3) = log 2. The omitted tail is geometric-majorized.
    a = sum(F(2, (2*j+1)*3**(2*j+1)) for j in range(48))/64
    b = a + F(18, 8*97*3**97*64)
    for d in (a, b):
        assert abs(inv*d-1) < U and abs(step-d) < U*d
        assert abs(step+low-d) < EPS*d
    return b, abs(low)


def gaussian(st, low):
    # Domain: -128 <= x.hi <= 0, |x.lo| <= 2^-36, 2^-350 <= s <= 11.
    # ULP(1.5*2^52 + x.hi*INV_STEP) = 1. Its low 32 bits are k mod 2^32.
    assert 128*93 < 12000 < 2**31
    assert -12000//64 >= -188
    assert (F(1, 3 * 2**538)) > F(1, 2**540)
    r1 = st/2 + 128*U + 12000*U*st
    r2 = F(1, 2**36) + 12000*low
    e = (r1+r2)*U + 2*TINY
    er = 12000*EPS*st + e + (r1+r2+e)*U + TINY
    r = F(55, 10000)
    assert r1+r2+er+12000*EPS*st < r

    # (ideal absolute magnitude, absolute rounding error). A single
    # rounding per FMA; coefficient conversion is included separately.
    def coeff(n):
        c = F(1, factorial(n))
        return c, c*U if n > 2 else F(0)

    def fma(x, y, z):
        (a, ea), (b, eb), (c, ec) = x, y, z
        mag = a*b + c
        err = a*eb + b*ea + ea*eb + ec
        return mag, err + (mag+err)*U + TINY

    x = r, er
    rr = fma(x, x, (0, 0))
    a = fma(x, coeff(3), coeff(2))
    b = fma(x, coeff(5), coeff(4))
    p = fma(rr, fma(rr, coeff(6), b), a)
    _, ep = fma(rr, p, x)
    # Taylor remainder; exp(r) <= 1/(1-r) for nonnegative r < 1.
    ed = ep + r**7/(factorial(7)*(1-r))
    delta = r/(1-r)
    # Work relative to the grid high word. Account for the omitted
    # low*expm1 product and rounding of fma(high,delta,low).
    lo = delta+ed+U
    el = lo*U + TINY
    error = EPS/(1-r) + U*delta + ed + el
    # s*2^q is exact. TwoProd retains the high product error. The FMA
    # adding the low word is rounded once; renormalization is exact.
    error += (lo+el+U)*U + TINY
    relative = error/((1-U-EPS)*(1-r))
    # cap() also applies sqrt(2*pi)'s relative correction. The incoming
    # normalized low word is <= u*hi, so its discarded cross term is <= u^2.
    cap = (1+relative)*(1+EPS)*(1+5*U**2)-1
    assert relative < cap < U/16
    return {"grid_points": 64, "radius": str(r), "gaussian_error_in_u": float(relative/U),
            "cap_error_in_u": float(cap/U)}


def ratio_error():
    # Relative to the supplied positive twofold gap and cap. Assume
    # 2^-350 <= gap.hi <= 1, 1/256 <= cap.hi <= 2, both low words at
    # most 4u times the high word. Let X=gap.hi, Y=cap.hi, q=RN(X/Y).
    # Bound the exact remainder E+F and absolute rounding errors in
    # units of X. E=X-q*Y, F=gap.lo-q*cap.lo.
    exact = U + 4*U*(2+U)
    rounded = exact*U + 2*TINY
    rounded += (exact+rounded)*U + TINY  # addition
    rounded += (exact+rounded)*U + TINY  # divide by Y, in units of X/Y
    # Replacing the exact denominator Y+cap.lo by Y costs at most:
    err = rounded + exact*4*U/(1-4*U)
    relative = err*(1+4*U)/(1-4*U)
    assert relative < 64*U**2
    return float(relative/U**2)


def fixed_radius():
    # fixed_scaled_cap(a,b,0): a/64 <= 5/32 is represented exactly.
    # Each multiply/divide pair discards <2 grid units. The alternating
    # terms decrease, so the partial sums stay in [0,1]. Squaring on
    # [0,1] costs at most twice the prior error plus one grid unit.
    y = F(5, 32)
    e = 48*2/(1-y) + 2**248*y**49/factorial(49)
    for _ in range(5):
        e = 2*e + 1
    assert e < 8192
    return float(e)


def verify(root):
    if not __debug__:
        raise RuntimeError("verification requires assertions")
    source = (root/'small/density.rs').read_text()
    assert sha256(source.encode()).hexdigest() == (
        '59665d3f3ec17c785ad0de527acf9240eab4c9b593bc78d8fd8a8b18b5aa49c8'), 'density binding'
    # The modified upper route is deliberately NOT the old upper algorithm.
    # Pin the whole live route, including every FMA dispatch annotation.
    assert sha256((root/'small/upper.rs').read_bytes()).hexdigest() == (
        '80cdf101ece2637f68e0d0213747797a70c0a71c167a91bf42491b8c10726d73'), 'upper binding'
    large = (root/'large.rs').read_text()
    integer = large[large.index('struct U256'):large.index('/// The shared v40 fixed-cap route.')]
    assert sha256(integer.encode()).hexdigest() == (
        'dc3692d95f279971caa79d9c3765373a00f8004194f9f30bb06a19729cdfadb9'), 'integer cap binding'
    return {**gaussian(*constants(source)), "fixed_cap_error_in_grid_units": fixed_radius(),
            "gap_ratio_error_in_u_squared": ratio_error(),
            "scope": "local factor, gap division and integer cap; no new whole-inverse certificate"}


if __name__ == "__main__":
    print(json.dumps(verify(Path(__file__).resolve().parents[1]/'src/experimental'), indent=2))
