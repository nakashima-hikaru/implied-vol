#!/usr/bin/env python3
"""Exact rational ledgers for Experimental's compact tables, tiny ATM, market skip, and backward Direct-D.

Uses Python standard-library exact Fractions only (no external mpmath or archived
reference checkout required). Checks:
1. Compact table bounds (M_COEFF_HI, NL, upper_degrees, FACINV sharing).
2. Tiny ATM inverse series (a = 0, 1e-100 <= b <= 2^-28): Machin pi enclosure,
   exact represented constants, and pre-rounding relative error < 4*u^2.
3. Market wide_upper skip margin: gap > m*(0.5 + 16*eps) strictly implies
   b < 0.5*cap0.hi even under a generous 2-ULP (4u) libm ln error on a <= 10.
4. Direct-D compensated backward recurrence: represented reciprocal factorials
   and exact rational error budget < u across all 17 h-cells and 5 t-regimes.
"""
from fractions import Fraction as F
import json
from math import factorial
from pathlib import Path
import re
import struct

U = F(1, 2**53)
NU = F(1, 2**700)
S_RES = F(2**30) * U * U
R_CELL = F(1, 4) + 128 * U
QL_CELL = 2 * U
RAD_CELL = R_CELL + QL_CELL


def decode_hex(bits_hex):
    return F(struct.unpack(">d", int(bits_hex, 16).to_bytes(8, "big"))[0])


def pi_bounds():
    """Machin's formula bounding pi with alternating rational series."""
    def atan_lo_hi(q, terms=40):
        s = sum(F((-1) ** j, (2 * j + 1) * q ** (2 * j + 1)) for j in range(terms))
        rem = F(1, (2 * terms + 1) * q ** (2 * terms + 1))
        return (s - rem, s) if terms % 2 else (s, s + rem)

    a5_lo, a5_hi = atan_lo_hi(5)
    a239_lo, a239_hi = atan_lo_hi(239)
    return 16 * a5_lo - 4 * a239_hi, 16 * a5_hi - 4 * a239_lo


def verify_compact_tables(root):
    mills_src = (root / "mills_constants.rs").read_text()
    const_src = (root / "small/constants.rs").read_text()
    upper_src = (root / "small/upper.rs").read_text()

    assert "static M_COEFF_HI: [[f64; 19]; 44]" in mills_src
    assert "static NL: [[f64; 2]; 4]" in const_src
    assert "static upper_degrees: [u8; 32]" in const_src
    assert "static exponential_coefficients:" not in const_src
    assert "FACINV[20]" in upper_src and "FACINV[k + 2]" in upper_src

    mills_deg = list(
        map(
            int,
            re.findall(
                r"\d+",
                const_src.split("static mills_degree:", 1)[1].split("=", 1)[1].split("];", 1)[0],
            ),
        )
    )
    upper_deg = list(
        map(
            int,
            re.findall(
                r"\d+",
                const_src.split("static upper_degrees:", 1)[1].split("=", 1)[1].split("];", 1)[0],
            ),
        )
    )
    assert len(mills_deg) == 44 and max(mills_deg) == 18
    assert len(upper_deg) == 32 and max(upper_deg) == 17
    return {
        "m_coeff_hi_cols": 19,
        "max_mills_degree": max(mills_deg),
        "max_upper_degree": max(upper_deg),
        "nl_cols": 2,
    }


def verify_tiny_atm(root):
    small_src = (root / "small.rs").read_text()
    body = small_src.split("fn tiny_atm(", 1)[1].split("\n#[inline]\npub(crate) fn solve", 1)[0]
    hi_hex = re.search(r"SQRT_TAU_HI: f64 = f64::from_bits\((0x[0-9a-f]+)\)", body).group(1)
    lo_hex = re.search(r"SQRT_TAU_LO: f64 = -f64::from_bits\((0x[0-9a-f]+)\)", body).group(1)
    c_hex = re.search(r"CUBIC_COEFF: f64 = f64::from_bits\((0x[0-9a-f]+)\)", body).group(1)
    k = decode_hex(hi_hex)
    l = -decode_hex(lo_hex)
    c = decode_hex(c_hex)

    pi_lo, pi_hi = pi_bounds()
    tau_lo, tau_hi = 2 * pi_lo, 2 * pi_hi
    # Check |(k + l) - sqrt(2*pi)| / sqrt(2*pi) < 0.5 * u^2 via squaring.
    kl = k + l
    eps_kl = F(1, 2) * U * U
    assert (kl * (1 - eps_kl)) ** 2 < tau_lo and tau_hi < (kl * (1 + eps_kl)) ** 2
    # Check |c - sqrt(2*pi)*pi/12| <= u * c via squaring.
    assert (c * (1 - U)) ** 2 < tau_lo * (pi_lo / 12) ** 2
    assert tau_hi * (pi_hi / 12) ** 2 < (c * (1 + U)) ** 2

    # Domain: 1e-100 <= b <= 2^-28. All intermediates are normal: b^2 >= 1e-200 > 2^-665.
    b_max = F(1, 2**28)
    b2_max = b_max * b_max
    # Error of b^2*c: |b^2 - exact| <= u*b2_max; |c - exact| <= u*c.
    c_term_err = (2 * U + U * U) * c * b2_max
    # Inner fma(b*b, c, l): single rounding of |l| + c*b2_max.
    inner_mag = abs(l) + c * b2_max
    inner_err = c_term_err + U * (inner_mag + c_term_err)
    # Multiply by b: adds <= u * (inner_mag + inner_err) relative to b.
    corr_err = inner_err + U * (inner_mag + inner_err)
    # Omitted series tail: sqrt(2*pi) * sum_{m>=2} d_m * b^(2m+1).
    # For erfinv(b), relative tail at b <= 2^-28 is bounded by (7*pi^2/480)*b^4 / (1 - b^2).
    tail_rel = (F(7, 480) * pi_hi * pi_hi * b2_max * b2_max) / (1 - b2_max)
    pre_fma_rel = eps_kl + corr_err / (k - abs(l)) + tail_rel
    assert pre_fma_rel < 4 * U * U
    return {
        "pre_fma_relative_error_in_u_squared": float(pre_fma_rel / (U * U)),
        "max_ulp_bound": float(F(1, 2) + pre_fma_rel / (2 * U)),
    }


def verify_market_skip(root):
    market_src = (root / "market.rs").read_text()
    assert "let in_seam_band = gap <= m * (limit + 16.0 * f64::EPSILON);" in market_src
    assert "let allow_wide_upper = limit != 0.5 || in_seam_band;" in market_src
    # When limit == 0.5 and gap > m*(0.5 + 32*u):
    # tv/m <= 0.5 - (32 - 1.5)*u (allowing 1.5u for tv+gap vs m on ITM/OTM).
    # Denom sqrt(F)*sqrt(K) and division add <= 4.01u relative.
    # On a <= 10, negative_abs_log_moneyness with generous 2-ULP (4u) libm ln
    # shifts a by <= 1.01u + 40u, so exp(-a/2) shifts by <= 20.505u; cap0 adds <= 1.1u.
    margin_u = 32
    tv_err_u = F(3, 2)
    denom_div_u = F(401, 100)
    cap0_u = F(11, 10)
    da_half_u = (F(101, 100) + 4 * 10) / 2
    lhs = (F(1, 2) - (margin_u - tv_err_u) * U) * (1 + denom_div_u * U)
    rhs = F(1, 2) * (1 - (da_half_u + cap0_u) * U)
    assert lhs < rhs
    return {
        "lhs_below_half_in_u": float((F(1, 2) - lhs) / U),
        "rhs_below_half_in_u": float((F(1, 2) - rhs) / U),
        "headroom_in_u": float((rhs - lhs) / U),
    }


def mills_enclosure(h, depth=28):
    """Exact rational [lo, hi] enclosure of Mills ratio M(h) for h > 0 via Laplace CF."""
    # conv(0) = 1/h > M(h); odd depths bound M(h) from below, even from above.
    def conv(n):
        v = F(0)
        for k in range(n, 0, -1):
            v = F(k) / (h + v)
        return F(1) / (h + v)

    assert depth % 2 == 0 and depth >= 2
    lo, hi = conv(depth - 1), conv(depth)
    assert lo < hi
    return lo, hi


def moment_upper_bounds(h, max_odd):
    """Exact rational upper bounds on odd moments I_{2j+1}(h) for h >= 0."""
    # For h = 0: I_{2j+1}(0) = 2^j * j!.
    # For h > 0: use exact Laplace CF enclosure of M(h) for I_1, I_3, and
    # I_{2j+1}(h) <= min(2^j * j!, (2j+1)! / h^(2j+2)) for high tails.
    out = {}
    if h == 0:
        for m in range(1, max_odd + 1, 2):
            j = (m - 1) // 2
            out[m] = F(2**j * factorial(j))
        return out
    m_lo, m_hi = mills_enclosure(h, 32 if h < 2 else 24)
    i1_lo = 1 - h * m_hi
    i1_hi = 1 - h * m_lo
    assert 0 < i1_lo < i1_hi
    out[1] = i1_hi
    i3_hi = (h * h + 3) * i1_hi - 1
    assert i3_hi > 0
    out[3] = min(i3_hi, F(6) / h**4)
    for m in range(5, max_odd + 1, 2):
        j = (m - 1) // 2
        out[m] = min(F(2**j * factorial(j)), F(factorial(m)) / h ** (m + 1))
    return out


def verify_direct_d_backward(root):
    src = (root / "small/direct_d.rs").read_text()
    high_block = src.split("static COEFF:", 1)[1].split("static LOW:", 1)[0].split("=", 1)[1]
    high = [
        decode_hex(a) if a else F(0)
        for a, _ in re.findall(r"f64::from_bits\((0x[0-9a-f]+)\)|(0\.0)", high_block)
    ]
    low = [
        decode_hex(v)
        for v in re.findall(
            r"f64::from_bits\((0x[0-9a-f]+)\)",
            src.split("static LOW:", 1)[1].split("static DEGREE:", 1)[0],
        )
    ]
    degrees = list(
        map(
            int,
            re.findall(
                r"\d+",
                src.split("static DEGREE:", 1)[1].split("=", 1)[1].split("];", 1)[0],
            ),
        )
    )
    assert len(high) == 17 * 16 and len(low) == 51 and len(degrees) == 17

    series = src.split("fn odd_series<", 1)[1].split("\n#[cfg(test)]", 1)[0]
    recips = {1: F(1.0 / 6.0)}
    for j_str, lit in re.findall(
        r"if TERMS > (\d+) \{\s*let r = fma\([^;]+,\s*([0-9.e+-]+)\),?\s*\);", series, re.S
    ):
        j = int(j_str)
        if j > 1:
            recips[j] = F(float(lit))
    assert set(recips) == set(range(1, 16)), sorted(recips)
    for j, val in recips.items():
        assert abs(val - F(1, factorial(2 * j + 1))) <= U / factorial(2 * j + 1)

    def selected_terms(regime, k, base_n):
        if regime == "three_quarter":
            return 10 if k >= 14 else 12 if k >= 12 else base_n
        if regime == "one":
            return 12 if k >= 12 else 14 if k >= 10 else base_n
        return base_n

    regimes = [
        ("middle", range(17), 6, F(1, 256)),
        ("quarter", range(17), 9, F(1, 16)),
        ("half", range(17), 12, F(1, 4)),
        ("three_quarter", range(4, 17), 14, F(9, 16)),
        ("one", range(4, 17), 16, F(1)),
    ]
    summary = {}
    for regime, cells, base_n, t2 in regimes:
        worst = F(0)
        for k in cells:
            count = selected_terms(regime, k, base_n)
            n = degrees[k]
            row = high[16 * k : 16 * (k + 1)][: n + 1]
            h_mag = abs(row[-1])
            err_native = F(0)
            for value in row[-2:2:-1]:
                mag = h_mag * R_CELL + abs(value)
                err_native = RAD_CELL * err_native + h_mag * QL_CELL + U * mag + NU
                h_mag = (1 + U) * mag + NU
            for _ in range(3):
                err_native = RAD_CELL * err_native

            hlo = max(F(0), F(k, 2) - 128 * U)
            hhi = F(k + 1, 2) + 128 * U
            Hmax = hhi * hhi
            moments = moment_upper_bounds(hlo, 2 * count + 1)
            i1, i3, itail = moments[1], moments[3], moments[2 * count + 1]
            # Inherited D0 model error is bounded by 1e-3 * u * I_1 on each cell.
            ed0 = err_native + S_RES + F(1, 1000) * U * i1
            h_low = (1 + U) * U * hhi / (1 - U) + NU
            eh = U * Hmax + 2 * hhi * h_low + h_low * h_low + NU
            th = (1 + U) * t2 + NU
            tl = U * t2 + NU
            t4_err = 2 * t2 * tl + tl * tl + U * th * th + NU
            t4_max = (1 + U) * th * th + NU

            u_mag = [F(0)] * (count + 2)
            u_err = [F(0)] * (count + 2)
            for j in range(count - 1, 0, -1):
                c1 = 4 * j + 3
                c2 = (2 * j + 3) * (2 * j + 2)
                f_exact = F(1, factorial(2 * j + 1))
                f_rep = recips[j]
                f_err = abs(f_rep - f_exact)
                a2_err = c2 * t4_err + U * c2 * t4_max + NU
                a2_max = (1 + U) * c2 * t4_max + NU
                v_mag, v_err = u_mag[j + 2], u_err[j + 2]
                in_mag = a2_max * v_mag + f_rep
                in_err = (
                    a2_max * v_err
                    + a2_err * v_mag
                    + f_err
                    + U * (in_mag + a2_max * v_err + a2_err * v_mag)
                    + NU
                )
                in_mag_r = (1 + U) * in_mag + NU
                hc_err = eh + U * ((1 + U) * Hmax + c1 + NU) + NU
                hc_max = (1 + U) * ((1 + U) * Hmax + c1 + NU) + NU
                a1_err = th * hc_err + tl * hc_max + U * th * hc_max + NU
                a1_max = (1 + U) * th * hc_max + NU
                un_mag, un_err = u_mag[j + 1], u_err[j + 1]
                out_mag = a1_max * un_mag + in_mag_r
                out_err = (
                    a1_max * un_err
                    + a1_err * un_mag
                    + in_err
                    + U * (out_mag + a1_max * un_err + a1_err * un_mag + in_err)
                    + NU
                )
                u_mag[j] = (1 + U) * out_mag + NU
                u_err[j] = out_err

            beta_error = 4 * U if (1 - U) * hlo * hlo - NU < 3 else F(0)
            ei3 = (Hmax + 3) * ed0 + beta_error * i1 + 2 * U * i3 + S_RES
            u1_m, u1_e = u_mag[1], u_err[1]
            u2_m, u2_e = u_mag[2], u_err[2]
            err_a = u1_m * ei3 + i3 * u1_e + ei3 * u1_e
            mag_a = i3 * u1_m
            err_b_in = 6 * (th * u2_m * ed0 + th * i1 * u2_e + tl * u2_m * i1)
            mag_b = 6 * th * u2_m * i1
            err_b_round = 2 * U * mag_b
            r_mag = mag_a + mag_b
            err_r = err_a + err_b_in + err_b_round + 4 * U * U * r_mag + NU
            err_tr = th * err_r + tl * r_mag + 4 * U * U * th * r_mag + NU
            tail = (
                itail
                * (t2**count)
                / factorial(2 * count + 1)
                / (1 - t2 / F(2 * count + 3))
            )
            total = ed0 + tail + err_tr + S_RES
            assert total < U, (regime, k, float(total / U))
            worst = max(worst, total)
        summary[regime] = float(worst / U)
    return summary


def verify(root):
    if not __debug__:
        raise RuntimeError("verification requires assertions")
    return {
        "compact_tables": verify_compact_tables(root),
        "tiny_atm": verify_tiny_atm(root),
        "market_skip": verify_market_skip(root),
        "direct_d_backward_max_in_u": verify_direct_d_backward(root),
    }


if __name__ == "__main__":
    print(json.dumps(verify(Path(__file__).resolve().parents[1] / "src/experimental"), indent=2))
