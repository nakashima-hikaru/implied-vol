"""Rational ledger for the AS1 tail; see docs/experimental-as1.md.

Assume RN-even, explicit FMA, gradual underflow and |relative ln error| <= u.
No numerical root samples enter these bounds. This does not certify other
routes, global monotonicity, market normalization, or platform log functions.
"""

import itertools
import math
import re
import struct
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial
from pathlib import Path

from verify_as1_atan import (
    FIT_MAX,
    U,
    approximation_table,
    bernstein_bounds,
    horner_rounding_bound,
    polynomial_error_bound,
    source_q_bound,
    verify_source,
)
from verify_experimental_density import verify as verify_density

SEED = F(33, 10000)
E = F(1, 2**36)


def number(word):
    return F(struct.unpack(">d", bytes.fromhex(word))[0])


def ln_bounds(x):
    """Exact dyadic enclosure of log(x), x >= 1."""
    assert x >= 1
    k = 0
    while x >= 2:
        x /= 2
        k += 1
    r = (x - 1) / (x + 1)

    def series(q):
        return sum(2 * q ** (2 * j + 1) / (2 * j + 1) for j in range(24))

    s = series(r) + k * series(F(1, 3))
    q = F(1, 3)
    e = 2 * (k + 1) * q**49 / (49 * (1 - q * q))
    return F(math.floor(s * 2**64), 2**64), F(math.ceil((s + e) * 2**64), 2**64)


def down(x):
    return F(x.numerator * 2**64 // x.denominator, 2**64)


def up(x):
    return -down(-x)


def eval_seed(L, U_, l, u, A, B):
    """Bound L -> y -> log price after cancelling the first-order terms."""
    # L in [L,U_], log(L) in [l,u], A in [A,B].
    r, R = 1 / U_, 1 / L
    p = 9 * l - 6 - B
    P = 9 * u - 6 - A
    assert p > 0
    c = F(27, 2) * l * l - (3 * B + 45) * u + 5 * A + 39
    C = F(27, 2) * u * u - (3 * A + 45) * l + 5 * B + 39
    f = min(c * r * r, c * R * R)
    F_ = max(C * r * r, C * R * R)
    # Actual binary64 seed differs from L-3l + p1/L + c2/L² by < 2^-36.
    low = p * r + f - E
    high = P * R + F_ + E
    assert 0 < low <= high
    d, D = down((3 * l - high) * r), up((3 * u - low) * R)
    assert 0 < d < D < F(1, 4)
    t, T = down(r / (1 - d)), up(R / (1 - D))
    assert T < F(1, 56)
    v, V = down(A * t * t), up(B * T * T)
    assert 0 <= v <= V < F(1, 100)

    # C(y)-1+3/y. Alternate integral bounds through orders 5 and 6.
    def atom(j, h, w):
        return (
            (factorial(2 * j) // (2**j * factorial(j)))
            * h**j
            * sum(comb(2 * j + 1, 2 * k + 1) * w**k for k in range(j + 1))
            / (1 - w) ** (2 * j + 1)
        )

    def leading(x, y, z):
        return x / (1 - x) - y * ((3 + z) / (1 - z) ** 3 - 3)

    e = leading(v, T, V)
    E_ = leading(V, t, v)
    for j in range(2, 7):
        if j % 2:
            e -= atom(j, T, V)
            E_ -= atom(j, t, v)
        else:
            if j <= 5:
                e += atom(j, t, v)
            E_ += atom(j, T, V)
    e, E_ = down(e), up(E_)
    z, Z = 3 * t - E_, 3 * T - e
    assert 0 < z < Z < F(1, 8)

    def tail(x):
        return sum(x**k / k for k in range(2, 6))

    def upper(x):
        return tail(x) + x**6 / (6 * (1 - x))

    lo = -F(3, 2) * high * R - F_ / 2 + F(3, 2) * tail(d) - (B / 2 + 3) * T * D + e - upper(Z) - E
    hi = -F(3, 2) * low * r - f / 2 + F(3, 2) * upper(D) - (A / 2 + 3) * t * d + E_ - tail(z) + E
    return down(lo), up(hi)


def seed():
    coarse = [70, 72, 75, 80, 90, 100, 120, 160, 250, 400, 750, 1500, 3000]
    intervals = [(F(x), F(y), F(0), F(25)) for x, y in itertools.pairwise(coarse)]
    count = 0
    lnb = lru_cache(maxsize=None)(ln_bounds)
    worst = 0
    while intervals:
        x, y, a, b = intervals.pop()
        l, u = lnb(x)[0], lnb(y)[1]
        try:
            lo, hi = eval_seed(x, y, l, u, a, b)
        except AssertionError:
            lo, hi = -1, 1
        if max(abs(lo), abs(hi)) <= SEED:
            count += 1
            worst = max(worst, abs(lo), abs(hi))
            continue
        assert y - x > F(1, 100000) or b - a > F(1, 100000), (
            x,
            y,
            a,
            b,
            float(lo),
            float(hi),
        )
        if (y - x) * 100 > x * (b - a):
            m = (x + y) / 2
            intervals.extend([(x, m, a, b), (m, y, a, b)])
        else:
            m = (a + b) / 2
            intervals.extend([(x, y, a, m), (x, y, m, b)])
    print(f"Seed: {count} boxes, |log(price/b)| <= {float(worst):.10f}")


def poly_add(a, b):
    return [x + y for x, y in itertools.zip_longest(a, b, fillvalue=F(0))]


def poly_mul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def mills(j):
    top = [F(1)]
    bot = [F(1)]
    for i in range(j, 0, -1):
        top, bot = poly_add(top, [0] + [x * i for x in bot]), top
    diff = poly_add(top, [-x for x in bot])
    assert diff[0] == 0
    return diff[1:], top


def quadrature(source, deep):
    maximum = F(0)
    for name, lo, hi, cc in [
        ("RULE3", 7, 14, "bd483c68a1f8af19"),
        ("RULE1", 12, 22, "bd158dc1342c3beb"),
        ("RULE2", 20, 56 if deep else 41, "bd24411894c19c79"),
    ]:
        literals = source.split("static " + name + ":", 1)[1].split("=", 1)[1].split("];", 1)[0]
        words = re.findall(r"f64::from_bits\(0x([0-9a-f]+)\)", literals)
        assert len(words) % 4 == 0 and 12 <= len(words) <= 20
        z, _, w, wl = [list(map(number, words[i::4])) for i in range(4)]
        assert all(F(7, 10) < v < 23 for v in z)
        assert all(F(1, 10000) < v < 1 for v in w)
        assert sum(w) < 1 and sum(x * y for x, y in zip(z, w)) < F(31, 10)
        assert abs(sum(w) + sum(wl) - 1 - number(cc)) < F(math.ulp(float(number(cc)))) / 2
        correction = abs(1 + number(cc) - sum(w))
        assert correction < U / 4
        num = [F(0)]
        den = [F(1)]
        for x, y in zip(z, w):
            num, den = (
                poly_add(poly_mul(num, [1, x]), [y * k for k in den]),
                poly_mul(den, [1, x]),
            )
        for degree in (24, 25):
            p, q = mills(degree)
            diff = poly_add(poly_mul(num, q), [-x for x in poly_mul(den, p)])
            denominator = poly_mul(den, q)
            left, right = F(1, hi * hi), 1 / (lo - F(1, 10**11)) ** 2
            n = 16
            worst = 0
            for j in range(n):
                t = left + (right - left) * j / n
                m, M = bernstein_bounds(diff, t, t + (right - left) / n)
                d = sum(v * t**k for k, v in enumerate(denominator))
                worst = max(worst, max(abs(m), abs(M)) / (d * U))
            # Max y/x² for x in [h-t,h+t]; guard rounding padded by 1e-11.
            # h <= x+t <= x+0.7; y>56 and a<=10 imply t<0.67.
            error = worst * U * (1 + F(7, 10) / (lo - F(1, 10**11))) ** 2 + correction
            maximum = max(maximum, error)
    assert maximum < (52 if deep else 2) * U
    print(f"Quadrature incl. centering: {float(maximum / U):.5f} u")
    return maximum


def log_and_gaussian():
    """The log calls choose a seed only. Check the twofold exponent range."""
    hi, lo = number("3fe62e42fefa39ef"), number("3c7abc9e3b39803f")
    series = sum(F(2, (2 * j + 1) * 3 ** (2 * j + 1)) for j in range(48))
    for log2 in [series, series + F(18, 8 * 97 * 3**97)]:
        assert abs(hi - log2) < U and abs(hi + lo - log2) < 4 * U**2

    # A coarse arctangent bracket easily suffices for the *seed* constant.
    def atan(x):
        return sum(F((-1) ** j, (2 * j + 1) * x ** (2 * j + 1)) for j in range(24))

    tau = 32 * atan(5) - 8 * atan(239)
    for x in (tau - F(8, 49 * 239**49), tau + F(32, 49 * 5**49)):
        for v in ln_bounds(x):
            assert abs(v / 2 - number("3fed67f1c864beb5")) < 2 * U
    # Normalized input: k<=4-(-1073)=1077. Scaled market quotient:
    # tv>=2^-1074, denominator<2^1024 and 1/2<=mt/md<2, so
    # eb=et-ed+adjust>=-1073-1024 and k<=2101 (round up to 2102).
    # The quotient of the resulting mantissas lies in [1/2,2].
    # |L - 2 log(a / (b sqrt(2 pi)))| < 2*(2102 + 3*1500 + 8)*u.
    # On 70..3000, |log L|<9; |p1|<=81, |c2|<2500 (termwise).
    # Absolute errors in l,r,A,p1,y0,c2,y, in u, rounded up.
    assert 2 * (2102 + 3 * 1500 + 8) * U < E
    assert 2 * (2102 * hi + 1) < 3000 and ln_bounds(F(3000))[1] < 9
    el, er, ea = 9, F(1, 70), 25
    ep = 9 * el + ea + 32 + 82
    ey0 = 3 * el + 3001 + ep / 70 + 82 * er + 3001
    ec = (F(27, 2) * el + 3 * ea + 121 + 250) * 9 + 250 * el + 5 * ea + 165 + 2501
    assert (ey0 + ec / 70**2 + 2501 * 4 * er**2 + 3001) * U < E

    # X = g + 1.5 log(y) - log C - log(ma/mb) + .5 log(2pi) - 20 log 2.
    # For y>=55, 1-3/y <= C <= 1/(1-25/y²), so |log C|<0.06.
    assert -9 < -SEED + F(3, 2) * ln_bounds(F(56))[0] - F(6, 100) - hi + F(9, 10) - 20 * hi - 100 * U
    assert SEED + F(3, 2) * ln_bounds(F(1500))[1] + F(6, 100) + hi + 1 - 20 * hi + 100 * U < -1
    # The larger exponents occur only in the outer band with smaller T.
    assert SEED + F(3, 2) * ln_bounds(F(3000))[1] + F(6, 100) + hi + 1 - 20 * hi + 100 * U < -F(2, 25)
    # sh = y/2+X+T/2 plus < 6000u. sh - y/2 exact; the low
    # part of the following subtraction is an error-free FastTwoSum.
    assert F(56, 4) > 9 + 6000 * U and F(25, 56) + 6000 * U < 1
    assert F(25, 1500) + 6000 * U < F(2, 25)
    assert 6000 * U < E
    # The remaining DD products, compensated division and low-word sums
    # contribute <10^5 u² to X (absolute) and to target (relative).
    assert 100000 * U**2 < U / 1000


def residual(quad, deep):
    source_q_bound()
    approx = polynomial_error_bound(FIT_MAX, approximation_table(8))
    horner, _ = horner_rounding_bound()
    assert approx < U / 4 and horner < U / 300
    # w_i>0, sum w_i<1, sum w_i*z_i<3.1. Since B>=y, sum of
    # |w_i(T-z_i)/B_i| < .056. The q*tail term adds at most .003.
    mag = F(3, 50)
    assert F(31, 10) / 56 + FIT_MAX * F(34, 100) < mag
    # |atan_rel'(q)|<=1/3 by its integral representation. At most
    # 18u relative error in q; allow 2u for the y*q multiplication.
    qerr = FIT_MAX * (18 * U / 3 + 2 * U)
    # 4u in T, 1u in T-z, 1u shifted FMA, 7u in w/B and
    # at most five sums per term (two FMAs, two adds and correction).
    slope = quad + approx + horner + qerr + 4 * U * F(25, 56**2) + 15 * U * mag
    assert slope < (55 if deep else 4) * U

    # |N/M| <= exp(SEED)/C < 1.07; M = mb*y*sqrt(y).
    # Charge u/16 for density, 0.02u extra for rawmul and DD residuals.
    assert 1 / ((1 - SEED) * (1 - F(3, 56))) < F(107, 100)
    # N_hi - M_hi exact. Two low sums (<.008 M each), final FMA
    # (<.075 M), subtraction (<.004 M) jointly cost <.1u M.
    diff = F(107, 100) * slope + F(11, 10) * (U / 16 + U / 50) + U / 10
    assert diff < (60 if deep else 5) * U
    # z = (exp(g)-1)/(exp(g)+1) = tanh(g/2). Denominator >1.99;
    # M_hi/M differs by <4u. Allow 2u more for sum and division.
    z = F(17, 10000)
    assert SEED / 2 + 32 * U < z
    dz = (diff + z * (diff + 8 * U + 3 * U)) / F(199, 100) + 2 * z * U
    assert dz < (31 if deep else 3) * U
    # 2*atanh(z) truncated after z^5; include the final rounded polynomial.
    gv = 2 * dz / (1 - z * z) + 2 * z**7 / (7 * (1 - z * z)) + 10 * z * U
    assert gv < (64 if deep else 7) * U
    print(f"Slope, log residual: {float(slope / U):.5f}, {float(gv / U):.5f} u")
    return gv


def derivatives():
    # C = E exp(Phi/y), v ~ Gamma(2,1), j uniform on [-1,1],
    # Phi = a*v*j/2 - v²/2 <= 25/2. Bound its tilted absolute moments.
    r = F(1, 55)
    assert 1 / (1 - 25 * r / 2) < F(13, 10)
    m = [
        F(13, 10) * sum(comb(i, k) * 5 ** (i - k) * F(factorial(i + k + 1), 2**k) for k in range(i + 1))
        for i in range(5)
    ]
    den = 1 - 3 * r
    assert F(49, 100) < (1 - 25 * r * r) / 2 and 1 / (2 * den) < F(54, 100)
    a = m[1] * r**2 / den
    b = (2 * m[1] * r**3 + m[2] * r**4) / den
    c = (6 * m[1] * r**4 + 6 * m[2] * r**5 + m[3] * r**6) / den
    d = (24 * m[1] * r**5 + 36 * m[2] * r**6 + 12 * m[3] * r**7 + m[4] * r**8) / den
    g2 = 25 * r**3 + F(3, 2) * r * r + b + a * a
    g3 = 75 * r**4 + 3 * r**3 + c + 3 * a * b + 2 * a**3
    g4 = 300 * r**5 + 9 * r**4 + d + 4 * a * c + 3 * b * b + 12 * a * a * b + 6 * a**4
    assert g2 / F(49, 100) < F(3, 1000)
    assert g3 / F(49, 100) < F(15, 100000)
    assert g4 < F(4, 10**6)
    return g4


def finish(gv, deep):
    g4 = derivatives()
    # p=-1/(2C), c=g''/(2p), d=g'''/(6p), n=2Cg.
    # Coefficients below include rounding, not just the analytic values.
    slope_budget = 55 if deep else 4
    en = 2 * F(101, 100) * gv + 2 * SEED * (slope_budget + 2 * F(101, 100)) * U + U / 100
    assert en < (132 if deep else 15) * U
    n = F(68, 10000)
    assert 2 * F(101, 100) * SEED + en < n
    c, d = F(16, 10000), F(26, 10**6)
    den = 1 - 2 * c * n - d * n * n
    step = F(7, 1000)
    assert n * (1 + c * n) / den + U < step
    # Ideal step with rounded coefficients solves
    # step*(1+2cn+d*n²) = n*(1+cn). The cubic inverse residual is
    # c*(step-n)² + d*step*(step²-n²).
    dx = (c * n * n + d * n**3) / den
    cubic = c * dx**2 + d * step * dx * (step + n)
    # Coefficient errors include the slope contribution to p; allow 10u
    # relative in the rational step and a conservative absolute bound in c,d.
    coeff = 100 if deep else 20
    cubic += en + coeff * U * (step**2 + step**3) + 11 * step * U
    gres = F(54, 100) * cubic + g4 * step**4 / 24
    dy = gres / F(49, 100)
    assert dy < (180 if deep else 35) * U
    # h²/y differs by <=3u. Restoring output uses a binomial in w
    # with coefficients bounded by one, and one final rounding.
    w = F(13, 100000)
    assert (step / 56 + 3 * U) * (1 + 5 * U) < w
    # Both corrected y and its exact root exceed 1499 in the far band.
    conv = dy / (2998 if deep else 110) + 30 * w * U + w**5 / (1 - w) + 30 * U**2
    rho = ((1 + conv) * (1 + U) - 1) / (2 * U)
    assert rho < F(2, 3)
    print(f"Conditional AS1 relative error / (2u): {float(rho):.6f} < 2/3")


def main():
    root = Path(__file__).resolve().parents[1] / "src/experimental"
    verify_source(root / "small/central.rs")
    verify_density(root)
    log_and_gaussian()
    seed()
    for deep in (False, True):
        print("1500 <= y < 3000" if deep else "56 < y < 1500")
        quad = quadrature((root / "small/constants.rs").read_text(), deep)
        finish(residual(quad, deep), deep)


if __name__ == "__main__":
    main()
