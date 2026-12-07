#!/usr/bin/env python3
"""Certify rho_J < 1 for concrete binary64 B17Final outputs using Arb balls.

Input rows are emitted by the Rust chart ("VOLFI_PROOF|h_bits|b_bits|s_bits").
No precomputed root, derivative, polynomial coefficient or conditioning value is
trusted. See docs/volfi-b17-proof.md for the theorem and scope.
"""

import argparse
import math
import string
import struct
from pathlib import Path

from flint import arb, ctx


def binary64(bits):
    if len(bits) != 16 or any(digit not in string.hexdigits for digit in bits):
        raise ValueError("expected 16 hexadecimal digits for binary64")
    value = struct.unpack(">d", bytes.fromhex(bits))[0]
    if not math.isfinite(value):
        raise ValueError("nonfinite binary64")
    num, den = value.as_integer_ratio()
    return arb(num) / den  # Exact dyadic at the working precision.


def rho_ball(h, b, candidate):
    """Return an enclosure of the exact attainable-error ratio, or fail closed."""
    if h < 0 or not b > 0 or not candidate > 0:
        raise ValueError("requires nonnegative h, positive price and volatility")

    sqrt2 = arb(2).sqrt()
    discount, growth = (-h / 2).exp(), (h / 2).exp()

    def residual(s):
        z = h / s
        return (discount * ((z - s / 2) / sqrt2).erfc()
                - growth * ((z + s / 2) / sqrt2).erfc()) / 2 - b

    # The solver value is merely a hint: no step relies on its accuracy.
    # Adjacent normal chart roots fit the initial bracket; allow expansion
    # for larger errors, but never assume an unverified sign.
    width = arb(2) ** -42
    for _ in range(42):
        lo, hi = candidate * (1 - width), candidate * (1 + width)
        if lo > 0 and residual(lo) < 0 and residual(hi) > 0:
            break
        width *= 2
    else:
        raise ValueError("did not prove opposite signs on a positive root bracket")

    for _ in range(44):
        midpoint = (lo + hi) / 2
        sign = residual(midpoint)
        if sign < 0:
            lo = midpoint
        elif sign > 0:
            hi = midpoint
        else:
            # Arb comparisons are strict: a ball containing zero proves neither
            # sign. Keep the last verified bracket rather than guessing.
            break

    root = lo.union(hi)
    vega = (-(h / root) ** 2 / 2 - root ** 2 / 8).exp() / (2 * arb.pi()).sqrt()
    denominator = (root + b / vega) * arb(2) ** -52
    if not denominator > 0:
        raise ValueError("did not prove a positive conditioning denominator")
    return abs(candidate - root) / denominator


def check_rows(path, expected):
    count = failures = inconclusive = 0
    worst = arb(0)
    seen = set()
    for line in path.read_text().splitlines():
        if not line.startswith("VOLFI_PROOF|"):
            continue
        count += 1
        try:
            _, h, b, s = line.split("|")
            key = (h.lower(), b.lower())
            if key in seen:
                raise ValueError("duplicate input bits")
            seen.add(key)
            ratio = rho_ball(*map(binary64, (h, b, s)))
        except ValueError as error:
            print(f"UNPROVED|{line}|{error}")
            inconclusive += 1
            continue
        upper = ratio.upper()
        if upper > worst:
            worst = upper
        if ratio < 1:
            continue
        if ratio >= 1:
            print(f"COUNTEREXAMPLE|{line}|rho={ratio.str(15)}")
            failures += 1
        else:
            print(f"UNPROVED|{line}|rho={ratio.str(15)}")
            inconclusive += 1
    certified = count - failures - inconclusive
    print(f"VOLFI_CERTIFICATE|rows={count}|certified={certified}"
          f"|counterexamples={failures}|inconclusive={inconclusive}"
          f"|max_upper_bound={worst.str(15)}")
    return count > 0 and count == expected and not failures and not inconclusive


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--expect", type=int, required=True)
    args = parser.parse_args()
    ctx.prec = 256
    if not check_rows(args.input, args.expect):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
