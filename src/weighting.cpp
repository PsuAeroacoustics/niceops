#include "weighting.hpp"

#include <cmath>
#include <limits>

#include "util/lanes_math.hpp"

using namespace niceops; // NOLINT(google-build-using-namespace) -- matches the rest of src/

namespace niceops {

double a_weighting(double frequency)
{
    // panam returns -300 rather than -inf at and below zero, so that a weighted
    // sum stays finite; keep that.
    if (frequency <= 0.0)
        return -300.0;

    const double f2 = frequency * frequency;
    const double f4 = f2 * f2;

    // Two pole pairs and a double pole pair, written as panam writes them so
    // the constants can be compared side by side.
    const double first = 1.562339 * f4
            / ((f2 + 107.65265 * 107.65265) * (f2 + 737.86223 * 737.86223));
    const double second = 2.242881e16 * f4
            / ((f2 + 20.598997 * 20.598997) * (f2 + 20.598997 * 20.598997)
                    * (f2 + 12194.22 * 12194.22) * (f2 + 12194.22 * 12194.22));

    return 10.0 * std::log10(first) + 10.0 * std::log10(second);
}

double c_weighting(double frequency)
{
    if (frequency <= 0.0)
        return -300.0;

    const double f2 = frequency * frequency;
    const double f4 = f2 * f2;
    // a_weighting's `second`, written the same way.  2.242881e16 is
    // 12194.22^4 10^(0.0619/10): the upper pole's numerator, squared for a
    // power ratio, and the 1 kHz normalization (IEC's C1000, -0.062 dB to the
    // standard's three figures; the curve reads -5.5e-7 dB at 1 kHz).
    const double ratio = 2.242881e16 * f4
            / ((f2 + 20.598997 * 20.598997) * (f2 + 20.598997 * 20.598997)
                    * (f2 + 12194.22 * 12194.22) * (f2 + 12194.22 * 12194.22));
    return 10.0 * std::log10(ratio);
}

namespace {

template <typename Weight>
std::vector<double> weighting_gains(const std::vector<double>& frequencies, BandLimits limits,
        Weight&& weight)
{
    std::vector<double> gains;
    gains.reserve(frequencies.size());
    for (const double frequency : frequencies)
    {
        // Exactly zero outside the limits, so an excluded band contributes
        // nothing at all rather than something very small.
        gains.push_back(limits.contains(frequency) ? std::pow(10.0, weight(frequency) / 10.0) : 0.0);
    }
    return gains;
}

} // namespace

std::vector<double> c_weighting_gains(const std::vector<double>& frequencies, BandLimits limits)
{
    return weighting_gains(frequencies, limits, c_weighting);
}

std::vector<double> a_weighting_gains(const std::vector<double>& frequencies, BandLimits limits)
{
    return weighting_gains(frequencies, limits, a_weighting);
}

namespace {

// 10 lg of the sum over bands of gain(band) 10^(level / 10), over the bands whose
// gains[band] is not 0: a band outside the limits is not read, whatever it holds.
// Two bands at a time (power_of_level): this runs over some 28 bands at every
// evaluation, and exp was a fifth of a spectral run.
template <typename Gain>
inline double weighted_level_of(const double* band_levels, const std::vector<double>& gains, Gain&& gain)
{
    Lanes sums = both(0.0);
    const std::size_t n = gains.size();
    std::size_t band = 0;
    while (band < n)
    {
        if (gains[band] == 0.0)
        {
            band++;
            continue;
        }
        const bool pair = band + 1 < n && gains[band + 1] != 0.0;
        sums += Lanes {gain(band), pair ? gain(band + 1) : 0.0}
                * power_of_level(Lanes {band_levels[band], pair ? band_levels[band + 1] : 0.0});
        band += 2;
    }
    const double total = sums[0] + sums[1];
    if (total <= 0.0)
        return -std::numeric_limits<double>::infinity();
    return 10.0 * std::log10(total);
}

} // namespace

double weighted_level(const double* band_levels, const std::vector<double>& gains)
{
    return weighted_level_of(band_levels, gains, [&](std::size_t band) { return gains[band]; });
}

double weighted_level(const double* band_levels, const std::vector<double>& gains,
        const double* ratios)
{
    return weighted_level_of(band_levels, gains, [&](std::size_t band) { return gains[band] * ratios[band]; });
}

std::size_t bands_in_range(const std::vector<double>& frequencies, BandLimits limits)
{
    std::size_t count = 0;
    for (const double frequency : frequencies)
    {
        if (limits.contains(frequency))
            count++;
    }
    return count;
}

} // namespace niceops
