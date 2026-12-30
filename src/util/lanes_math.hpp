#pragma once

// 10^(x/10) and 10 lg x for two values at once, for loops that take one a band.
// A spectrum's bands are independent, so the two lanes halve what libm's scalar
// calls cost; for a single value libm is the faster (internals/performance.md).
//
// Rational approximations from Cephes (S. L. Moshier, exp.c and log.c), within
// 2 ulp of libm's.  Arguments they do not cover -- NaN, an infinity, a level past
// +-3000 dB, a power ratio of 0 -- go to libm, as does everything where the
// compiler has no vector types, so either function is defined wherever libm's is.

#include <cmath>

#include "lanes.hpp"

namespace niceops {

// 10^(level / 10) of each lane.
inline Lanes power_of_level(Lanes level)
{
    constexpr double ln10_over_10 = 0.23025850929940456840;
#if defined(__GNUC__)
    const Lanes x = level * both(ln10_over_10);
    if (x[0] > -700.0 && x[0] < 700.0 && x[1] > -700.0 && x[1] < 700.0)
    {
        // x = n ln 2 + r, |r| <= ln 2 / 2, with ln 2 in two parts.  Adding 1.5 2^52
        // rounds to the integer n and leaves it in the sum's low bits.
        const Lanes shifter = both(6755399441055744.0);
        const Lanes shifted = x * both(1.4426950408889634073599) + shifter;
        const Lanes n = shifted - shifter;
        Lanes r = x - n * both(6.93145751953125e-1);
        r = r - n * both(1.42860682030941723212e-6);
        const Lanes rr = r * r;
        const Lanes p = r
                * ((both(1.26177193074810590878e-4) * rr + both(3.02994407707441961300e-2)) * rr
                        + both(9.99999999999999999910e-1));
        const Lanes q = ((both(3.00198505138664455042e-6) * rr + both(2.52448340349684104192e-3)) * rr
                                + both(2.27265548208155028766e-1)) * rr
                + both(2.00000000000000000005e0);
        const Lanes power = both(1.0) + both(2.0) * (p / (q - p));
        // Times 2^n, by adding n to the exponent.
        return (Lanes) ((LaneBits) power + ((LaneBits) shifted << 52));
    }
#endif
    return Lanes {std::exp(level[0] * ln10_over_10), std::exp(level[1] * ln10_over_10)};
}

// 10 lg(ratio) of each lane.
inline Lanes level_of_power(Lanes ratio)
{
#if defined(__GNUC__)
    if (ratio[0] > 1e-300 && ratio[0] < 1e300 && ratio[1] > 1e-300 && ratio[1] < 1e300)
    {
        // ratio = m 2^e with m in [sqrt(1/2), sqrt(2)): the exponent counted from
        // sqrt(1/2)'s, then left in the low bits of 1.5 2^52 to be read as a double.
        constexpr unsigned long long exponent_bits = 0x7ff0000000000000ULL, one = 0x3ff0000000000000ULL;
        constexpr unsigned long long half_root = 0x3fe6a09e667f3bcdULL; // sqrt(1/2)
        const LaneBits offset = (LaneBits) ratio + LaneBits {one - half_root, one - half_root};
        const LaneBits scale = offset & LaneBits {exponent_bits, exponent_bits};
        const Lanes m = (Lanes) ((LaneBits) ratio - scale + LaneBits {one, one});
        const Lanes shifter = both(6755399441055744.0);
        const Lanes e = (Lanes) ((LaneBits) shifter + (scale >> 52)) - shifter - both(1023.0);
        // ln m = f - f^2 / 2 + f^3 P(f) / Q(f).
        const Lanes f = m - both(1.0);
        const Lanes ff = f * f;
        const Lanes p = ((((both(1.01875663804580931796e-4) * f + both(4.97494994976747001425e-1)) * f
                                   + both(4.70579119878881725854e0)) * f
                                  + both(1.44989225341610930846e1)) * f
                                + both(1.79368678507819816313e1)) * f
                + both(7.70838733755885391666e0);
        const Lanes q = ((((f + both(1.12873587189167450590e1)) * f + both(4.52279145837532221105e1)) * f
                                 + both(8.29875266912776603211e1)) * f
                                + both(7.11544750618563894466e1)) * f
                + both(2.31251620126765340583e1);
        const Lanes tail = f * (ff * p / q) - both(0.5) * ff;
        // lg e and lg 2 each in two parts, the small terms summed first.
        Lanes lg = (f + tail) * both(7.00731903251827651129e-4) + tail * both(4.3359375e-1);
        lg = lg + e * both(2.48745663981195213739e-4);
        lg = lg + f * both(4.3359375e-1);
        lg = lg + e * both(3.0078125e-1);
        return both(10.0) * lg;
    }
#endif
    return Lanes {10.0 * std::log10(ratio[0]), 10.0 * std::log10(ratio[1])};
}

} // namespace niceops
