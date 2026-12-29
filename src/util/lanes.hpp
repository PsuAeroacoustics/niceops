#pragma once

// Two doubles worked on together: the GCC/Clang vector type where there is
// one, and a plain struct that says the same thing where there is not.  For
// loops the compiler will not vectorize on its own -- the PE's march across
// Pade terms (pe.cpp), and the band-averaged pair sum (urban.cpp), whose
// double divides it judges not worth it, a spectrum's blend, exponentials and
// ground correction (sphere_database.cpp, weighting.cpp).  Either spelling indexes with [], so
// code using it is written once.

#include <cstddef>
#include <cstring>

namespace niceops {

#if defined(__GNUC__)

// Clang defines __GNUC__ too, so the one test covers both.
typedef double Lanes __attribute__((vector_size(2 * sizeof(double))));

// The same two lanes as bits, for masks and exponents.  Unsigned, so that a shift
// is defined.
typedef unsigned long long LaneBits __attribute__((vector_size(2 * sizeof(unsigned long long))));

// Comparisons, lane by lane: all ones where they hold.
inline LaneBits greater(Lanes a, Lanes b)
{
    return (LaneBits) (a > b);
}

inline LaneBits differ(Lanes a, Lanes b)
{
    return (LaneBits) (a != b);
}

inline Lanes select(LaneBits mask, Lanes where_set, Lanes elsewhere)
{
    return (Lanes) (((LaneBits) where_set & mask) | ((LaneBits) elsewhere & ~mask));
}

#else

struct Lanes
{
    double v[2];

    double operator[](std::size_t lane) const
    {
        return v[lane];
    }
    double& operator[](std::size_t lane)
    {
        return v[lane];
    }
};

inline Lanes operator+(Lanes a, Lanes b)
{
    return Lanes {{a.v[0] + b.v[0], a.v[1] + b.v[1]}};
}

inline Lanes operator-(Lanes a, Lanes b)
{
    return Lanes {{a.v[0] - b.v[0], a.v[1] - b.v[1]}};
}

inline Lanes operator*(Lanes a, Lanes b)
{
    return Lanes {{a.v[0] * b.v[0], a.v[1] * b.v[1]}};
}

inline Lanes operator/(Lanes a, Lanes b)
{
    return Lanes {{a.v[0] / b.v[0], a.v[1] / b.v[1]}};
}

inline Lanes& operator+=(Lanes& a, Lanes b)
{
    return a = a + b;
}

struct LaneBits
{
    unsigned long long v[2];
};

inline LaneBits operator&(LaneBits a, LaneBits b)
{
    return LaneBits {{a.v[0] & b.v[0], a.v[1] & b.v[1]}};
}

inline LaneBits operator|(LaneBits a, LaneBits b)
{
    return LaneBits {{a.v[0] | b.v[0], a.v[1] | b.v[1]}};
}

inline LaneBits operator~(LaneBits a)
{
    return LaneBits {{~a.v[0], ~a.v[1]}};
}

inline LaneBits greater(Lanes a, Lanes b)
{
    return LaneBits {{a.v[0] > b.v[0] ? ~0ULL : 0ULL, a.v[1] > b.v[1] ? ~0ULL : 0ULL}};
}

inline LaneBits differ(Lanes a, Lanes b)
{
    return LaneBits {{a.v[0] != b.v[0] ? ~0ULL : 0ULL, a.v[1] != b.v[1] ? ~0ULL : 0ULL}};
}

inline Lanes select(LaneBits mask, Lanes where_set, Lanes elsewhere)
{
    return Lanes {{mask.v[0] != 0 ? where_set.v[0] : elsewhere.v[0], mask.v[1] != 0 ? where_set.v[1] : elsewhere.v[1]}};
}

#endif

inline Lanes both(double value)
{
    return Lanes {value, value};
}

// Two consecutive doubles, wherever they lie.
inline Lanes load_lanes(const double* p)
{
    Lanes v;
    std::memcpy(&v, p, sizeof v);
    return v;
}

} // namespace niceops
