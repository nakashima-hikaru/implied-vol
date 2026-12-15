//! Recover inverse coordinates directly from quoted market prices at both
//! endpoints. Rounding a normalized price first can lose the entire distance
//! to the cap, and even a strictly positive time value can round to zero.
use super::{large, small};
use crate::lets_be_rational::bs_option_price::negative_abs_log_moneyness;

/// Positive expiry, price strictly below the market cap. As in the shared
/// builder, the quoted (binary64) intrinsic value is the zero-vol boundary.
#[inline]
pub(crate) fn invert(price: f64, f: f64, k: f64, t: f64, cap: f64, intrinsic: f64) -> Option<f64> {
    if price <= intrinsic {
        return (price == intrinsic).then_some(0.0);
    }
    let m = f.min(k);
    let gap = cap - price;
    // If cap > 2m on the ITM side, cap-m may have rounded. In that
    // region cap-price is exact (Sterbenz). Otherwise intrinsic is exact.
    let tv = if intrinsic > m {
        m - gap
    } else {
        price - intrinsic
    };
    let a = -negative_abs_log_moneyness(f, k);
    // Above half the cap the market gap is exact by Sterbenz. The
    // wide-moneyness table accepts the whole interval d <= 1/2; for
    // smaller a retain the original normal-quantile guard d <= 1/4.
    let limit = if a > 0.5 && m >= 2.0 * f64::MIN_POSITIVE {
        0.5
    } else {
        0.25
    };
    let boundary = limit * m;
    let s = if a > 10.0 || (m < f64::MIN_POSITIVE && gap < tv) {
        // Work in units of the OTM price cap m; no sqrt(F*K) here.
        large::market(a, tv, gap, m)
    } else if gap <= boundary {
        small::market_upper(a, gap, m)
    } else {
        let b = if m < f64::MIN_POSITIVE {
            // a <= 10: both amounts are small enough to scale together.
            let shift = 18014398509481984.0; // 2^54
            (tv * shift) / ((f * shift).sqrt() * (k * shift).sqrt())
        } else if f == k {
            tv / f
        } else {
            tv / (f.sqrt() * k.sqrt())
        };
        if b < f64::MIN_POSITIVE {
            if a == 0.0 {
                return Some(microscopic_atm(tv, m, t));
            }
            // Here tv > 0, f != k and sqrt(f)*sqrt(k) is normal:
            // for subnormal m and a <= 10, even the smallest positive
            // quote normalizes above 2^-61.
            small::market_tail(a, tv, f.sqrt() * k.sqrt())
        } else {
            let in_seam_band = gap <= m * (limit + 16.0 * f64::EPSILON);
            // When limit == 0.5 and gap exceeds m*(0.5 + 16*eps), the normalized
            // quote stays strictly below 0.5*exp(-a/2), so wide_upper cannot accept.
            let allow_wide_upper = limit != 0.5 || in_seam_band;
            let total = small::solve_with_upper(a, b, allow_wide_upper);
            if total.is_finite() && in_seam_band {
                // Rounded beta can place a quote just below the switch
                // above its exact boundary. Limit the lower-side result
                // to the seam value only in this thin rounding band.
                total.min(small::market_upper(a, boundary, m))
            } else {
                total
            }
        }
    };
    (s > 0.0 && s.is_finite()).then(|| s / t.sqrt())
}

#[cold]
fn microscopic_atm(price: f64, cap: f64, t: f64) -> f64 {
    // s = sqrt(2*pi)*b*(1+O(b^2)). Here b < 2^-1022 and price <= 4.
    // Scale before dividing: sqrt(t) can be as small as 2^-537, so even
    // a total volatility below the subnormal range can annualize normally.
    const SCALE: f64 = f64::from_bits(1623_u64 << 52); // 2^600
    (price * SCALE / cap) * std::f64::consts::TAU.sqrt() / t.sqrt() / SCALE
}
