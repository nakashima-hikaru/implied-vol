#!/usr/bin/env python3
"""Exact rational dominance checks for Experimental's static FastTwoSum calls.

These check the sufficient inequalities, not the entire archived model or
a universal accuracy bound for market prices. See docs/experimental-market.md.
"""
import ast
from fractions import Fraction as F
from math import factorial, prod
from pathlib import Path
import re
import struct

from central_expansion import CONVERSION_LENGTHS, restore_central_source

U = F(1, 2**53)
TINY = F(1, 2**1074)
RADIUS = F(251, 1000)  # includes twofold coordinate rounding on the half-unit cells


def table(path, name):
    raw = path.read_text().split("static " + name + ":", 1)[1].split("=", 1)[1]
    raw = raw.split("];", 1)[0] + "]"

    def decode(match):
        return repr(struct.unpack(">d", int(match[1], 16).to_bytes(8, "big"))[0])

    return ast.literal_eval(re.sub(r"f64::from_bits\((0x[0-9a-f]+)\)", decode, raw))


def rounded(bound):
    return (1 + U) * bound + TINY


def horner(coefficients, x, stages):
    """Magnitude and max |rounded product|/|coefficient| at final stages.

    Coefficients in ascending order. Include all tail terms, even those
    omitted by lower runtime degrees. Round product and sum separately to
    dominate both fused and unfused high-part recurrences.
    """
    p = worst = F(0)
    for i in reversed(range(len(coefficients))):
        product = rounded(x * p)
        c = abs(F(coefficients[i]))
        if i < stages:
            worst = max(worst, product / c)
        p = rounded(product + c)
    return p, worst


def verify(root):
    if not __debug__:
        raise RuntimeError("assertions required")
    central = root / "small/central.rs"
    restore_central_source(central.read_text())
    d0 = table(root / "small/direct_d.rs", "COEFF")
    mills = table(root / "mills_constants.rs", "M_COEFF_HI")
    assert len(d0) == 17 and all(len(c) == 16 for c in d0)
    assert len(mills) == 44 and all(len(c) == 25 for c in mills)
    assert "if kx >= 7 && ky >= 7" in (root / "small.rs").read_text()
    assert "err += (product - (sum - c[i]))" in (root / "small/direct_d.rs").read_text()
    assert "er + ((prod - (sm - c)) + cl)" in (root / "small/upper.rs").read_text()

    # h >= 0 for single_mills; both compact upper arguments are nonnegative.
    # For dual_mills check rows 7..43 only; the next lower row fails this test.
    bounds = {
        "direct_d": max(horner(c, RADIUS, 3)[1] for c in d0),
        "dual_mills": max(horner(c, RADIUS, 3)[1] for c in mills[7:]),
        "nonnegative_mills": max(horner(c, RADIUS, 3)[1] for c in mills[12:]),
    }
    assert horner(mills[6], RADIUS, 3)[1] > 1  # negative control

    chi = [float(F(1, factorial(j))) for j in range(1, 18, 2)]
    bounds["sinhc"] = horner(chi, F(51, 1000), 4)[1]
    # Padded A and w bounds from verify_central_expansion. Its final
    # high().lo > low bound also licenses the last scalar rounding.
    w = F(391, 1000)
    rows = []
    for j, keep in enumerate(CONVERSION_LENGTHS[:7]):
        c = table(root / "small/constants.rs", f"conversion_{j}")
        rows.append(horner(c[-keep:][::-1], w, 0)[0])
    bounds["conversion"] = rounded(w * horner(rows, F(203, 1000), 0)[0])
    assert all(x < 1 for x in bounds.values()), bounds

    # Taylor remainder of the divided Mills expression in the market tail.
    remainder = F(prod(range(1, 24, 2)), 32**22)
    assert remainder < F(3, 10**22)
    return {k: float(v) for k, v in bounds.items()}


if __name__ == "__main__":
    print(verify(Path(__file__).resolve().parents[1] / "src/experimental"))
