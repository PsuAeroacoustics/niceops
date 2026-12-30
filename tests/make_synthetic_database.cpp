// Writes a spectral sphere database whose every level is a closed form, for the
// CTest cases whose goldens must not move when a shipped database is rebuilt
// (CMakeLists.txt, synthetic_*, tones_sum_*).
//
//   make_synthetic_database OUT.nod [--lossless 0|1] [--rotors 0|1] [--hole 0|1] [--path_angle NAME]
//
// Five conditions of advance ratio and flight path angle at one thrust
// coefficient, a 10 degree grid over the whole sphere, and the 24 one-third-octave
// bands from 50 Hz to 10 kHz.  A band's level (dB re 20 uPa at 30.48 m) is smooth
// in direction, band and condition:
//
//   90 - 6 (log2(f / 250) / 3)^2 + 5 d_f - 3 d_s - 4 d_u + 2 d_f d_s log2(f / 250)
//      + 20 (mu - 0.2) + 0.1 gamma
//
// with d the direction's components forward, to starboard and up.
//
// --lossless 1 marks the levels lossless (absorption then runs from the hub).
//
// --rotors 1 makes it a format 2 database of three rotors, with the bands silent
// (-60 dB): the source tests/data/tones_expected.py sums on its own.  Its
// `rotors` and `directivity` restate the ones here; change both.
//
// --hole 1 leaves the sphere at mu = 0.2, gamma = 0 (sphere 4) with no level
// anywhere below the rotor, as a pass the array never heard would.
//
// --path_angle NAME records flight_path_angle_reference = NAME.
//
// It records neither its spheres' origins (condition_origin) nor the air density
// its weight coefficient was formed with, so no whole vehicle: the cases that
// need a database without them read it, since every shipped one has both.
//
// Exits nonzero with the first failure on stderr.

#include <netcdf.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace {

constexpr double pi = 3.14159265358979323846;

void check(int status, const char* what)
{
    if (status != NC_NOERR)
    {
        std::cerr << "make_synthetic_database: " << what << ": " << nc_strerror(status) << "\n";
        std::exit(1);
    }
}

struct Condition
{
    double mu, gamma;
};

struct Rotor
{
    const char* tag;
    const char* sync_group; // empty: alone
    double center[3]; // forward, starboard, up, m
    double sense;
    double hertz; // the shaft's, at mu = 0.2
    std::vector<int> harmonics;
};

const std::vector<Condition> conditions = {{0.0, -24.0}, {0.0, 35.0}, {0.4, -24.0}, {0.4, 35.0}, {0.2, 0.0}};

const std::vector<Rotor> rotors = {
    {"left", "main", {1.5, -2.0, 0.6}, 1.0, 52.0, {2, 4, 7}},
    {"right", "main", {-1.0, 2.2, 0.3}, -1.0, 52.0, {2, 4, 7}},
    {"tail", "", {-6.0, 0.4, 1.0}, 1.0, 61.0, {2, 3}},
};

// A tone's complex amplitude (re 20 uPa) toward the direction (f, s, u), at the
// condition (mu, gamma): linear in both, so that the blend between conditions
// is the same form.
std::complex<double> directivity(std::size_t rotor, int harmonic, double f, double s, double u, const Condition& c)
{
    const std::complex<double> i(0.0, 1.0);
    const double sense = rotors[rotor].sense, r = static_cast<double>(rotor), m = harmonic;
    const std::complex<double> turn = f + i * sense * s;
    const double strength = 3.0e4 / m * (1.0 + 0.8 * (c.mu - 0.2) + 0.01 * c.gamma);
    return strength * (1.0 + (0.5 + 0.1 * r) * f + 0.3 * i * s - 0.4 * u + 0.25 * turn * turn + 0.2 * i * u * turn);
}

double band_level(double frequency, double f, double s, double u, const Condition& c)
{
    const double octaves = std::log2(frequency / 250.0);
    return 90.0 - 6.0 * octaves * octaves / 9.0 + 5.0 * f - 3.0 * s - 4.0 * u + 2.0 * f * s * octaves
            + 20.0 * (c.mu - 0.2) + 0.1 * c.gamma;
}

double a_weighting(double f)
{
    const auto r = [](double x) {
        const double q = x * x;
        return 12194.0 * 12194.0 * q * q
                / ((q + 20.6 * 20.6) * std::sqrt((q + 107.7 * 107.7) * (q + 737.9 * 737.9)) * (q + 12194.0 * 12194.0));
    };
    return 20.0 * std::log10(r(f) / r(1000.0));
}

int scalar(int group, const char* name, nc_type type)
{
    int id = 0;
    check(nc_def_var(group, name, type, 0, nullptr, &id), name);
    return id;
}

int array(int group, const char* name, const std::vector<int>& dims)
{
    int id = 0;
    check(nc_def_var(group, name, NC_DOUBLE, static_cast<int>(dims.size()), dims.data(), &id), name);
    return id;
}

void put(int group, int var, double value)
{
    check(nc_put_var_double(group, var, &value), "scalar");
}

void put(int group, int var, const std::vector<double>& values)
{
    check(nc_put_var_double(group, var, values.data()), "array");
}

void put_text(int group, const char* name, const std::string& value)
{
    check(nc_put_att_text(group, NC_GLOBAL, name, value.size(), value.c_str()), name);
}

} // namespace

int main(int argc, char* argv[])
{
    std::string path_angle;
    bool lossless = false, with_rotors = false, hole = false, usage = argc < 2 || argc % 2 != 0;
    for (int i = 2; i + 1 < argc; i += 2)
    {
        const std::string key = argv[i], value = argv[i + 1];
        if (key == "--lossless")
            lossless = value == "1";
        else if (key == "--rotors")
            with_rotors = value == "1";
        else if (key == "--hole")
            hole = value == "1";
        else if (key == "--path_angle")
            path_angle = value;
        else
            usage = true;
    }
    if (usage)
    {
        std::cerr << "usage: make_synthetic_database OUT.nod [--lossless 0|1] [--rotors 0|1] [--hole 0|1] "
                     "[--path_angle NAME]\n";
        return 2;
    }
    const std::filesystem::path out = argv[1];
    std::error_code ignored; // nc_create says what a missing directory does
    if (out.has_parent_path())
        std::filesystem::create_directories(out.parent_path(), ignored);

    std::vector<double> phis, thetas, bands;
    for (int d = -180; d < 180; d += 10)
        phis.push_back(d);
    for (int d = 0; d <= 180; d += 10)
        thetas.push_back(d);
    for (int b = 17; b <= 40; b++) // the nominal centers, ISO 266
    {
        const double nominal[10] = {1.0, 1.25, 1.6, 2.0, 2.5, 3.15, 4.0, 5.0, 6.3, 8.0};
        bands.push_back(nominal[b % 10] * std::pow(10.0, b / 10));
    }
    // Every channel: phi (the angle about the nose from straight down toward
    // starboard) in rows, theta (from the nose) within.
    std::vector<double> phi, theta, forward, starboard, up;
    for (const double p : phis)
        for (const double t : thetas)
        {
            phi.push_back(p);
            theta.push_back(t);
            forward.push_back(std::cos(t * pi / 180.0));
            starboard.push_back(std::sin(t * pi / 180.0) * std::sin(p * pi / 180.0));
            up.push_back(-std::sin(t * pi / 180.0) * std::cos(p * pi / 180.0));
        }
    const std::size_t channels = phi.size();

    int file = 0;
    check(nc_create(argv[1], NC_NETCDF4 | NC_CLOBBER, &file), "create");
    int channel_dim = 0, band_dim = 0, phi_dim = 0, theta_dim = 0;
    check(nc_def_dim(file, "channels", channels, &channel_dim), "channels");
    check(nc_def_dim(file, "frequency", bands.size(), &band_dim), "frequency");
    check(nc_def_dim(file, "PHI", phis.size(), &phi_dim), "PHI");
    check(nc_def_dim(file, "THETA", thetas.size(), &theta_dim), "THETA");
    const int same_grid = scalar(file, "same_grid", NC_SHORT), shared = scalar(file, "shared_grid_and_frequency", NC_SHORT),
              fixed = scalar(file, "fixed_load_factor", NC_SHORT), version = scalar(file, "database_version", NC_INT);
    const int phi_var = array(file, "phi", {channel_dim}), theta_var = array(file, "theta", {channel_dim}),
              band_var = array(file, "frequency", {band_dim});
    if (lossless)
    {
        const int one = 1;
        check(nc_put_att_int(file, NC_GLOBAL, "sphere_levels_lossless", NC_INT, 1, &one), "sphere_levels_lossless");
    }
    if (!path_angle.empty())
        put_text(file, "flight_path_angle_reference", path_angle);
    if (with_rotors)
    {
        put_text(file, "sources", "left,right,tail");
        put_text(file, "band_content", "broadband");
    }
    put(file, same_grid, 1.0);
    put(file, shared, 1.0);
    put(file, fixed, 1.0);
    put(file, version, with_rotors ? 2.0 : 1.0);
    // databases/B407.json's rotor: the tones' near field takes its conditions'
    // flight speeds from the tip speed.
    put(file, scalar(file, "main_rotor_radius_meters", NC_DOUBLE), 5.334);
    put(file, scalar(file, "main_rotor_tip_speed_meters_per_sec", NC_DOUBLE), 230.7);
    put(file, phi_var, phi);
    put(file, theta_var, theta);
    put(file, band_var, bands);

    for (std::size_t i = 0; i < conditions.size(); i++)
    {
        const Condition& c = conditions[i];
        int group = 0;
        check(nc_def_grp(file, ("sphere" + std::to_string(i)).c_str(), &group), "sphere group");
        put(group, scalar(group, "radius", NC_DOUBLE), 30.48);
        put(group, scalar(group, "rotor_scale", NC_DOUBLE), 1.0);
        put(group, scalar(group, "advance_ratio", NC_DOUBLE), c.mu);
        put(group, scalar(group, "flight_path_angle", NC_DOUBLE), c.gamma);
        put(group, scalar(group, "thrust_coefficient", NC_DOUBLE), 0.004335);
        const bool holed = hole && c.mu == 0.2;
        std::vector<double> amplitude, dba;
        for (std::size_t k = 0; k < channels; k++)
        {
            double energy = 0.0;
            for (const double f : bands)
            {
                amplitude.push_back(holed && up[k] < 0.0 ? -std::numeric_limits<double>::infinity()
                                : with_rotors            ? -60.0
                                                         : band_level(f, forward[k], starboard[k], up[k], c));
                energy += std::pow(10.0, 0.1 * (amplitude.back() + a_weighting(f)));
            }
            dba.push_back(10.0 * std::log10(energy));
        }
        put(group, array(group, "dBA", {channel_dim}), dba);
        put(group, array(group, "EAA", {channel_dim}), std::vector<double>(channels, 0.0));
        put(group, array(group, "amplitude", {phi_dim, theta_dim, band_dim}), amplitude);
        if (!with_rotors)
            continue;
        for (std::size_t s = 0; s < rotors.size(); s++)
        {
            const Rotor& rotor = rotors[s];
            int source = 0, tone_dim = 0, xyz_dim = 0, harmonic_var = 0;
            check(nc_def_grp(group, rotor.tag, &source), rotor.tag);
            check(nc_def_dim(source, "tone", rotor.harmonics.size(), &tone_dim), "tone");
            check(nc_def_dim(source, "xyz", 3, &xyz_dim), "xyz");
            put_text(source, "phase_reference", "rotor_azimuth");
            if (*rotor.sync_group)
                put_text(source, "sync_group", rotor.sync_group);
            const double hertz = rotor.hertz * (1.0 + 0.1 * (c.mu - 0.2));
            std::vector<double> frequency, level, phase, incoherent;
            for (const int m : rotor.harmonics)
                frequency.push_back(m * hertz);
            for (std::size_t k = 0; k < channels; k++)
                for (std::size_t h = 0; h < rotor.harmonics.size(); h++)
                {
                    const auto a = directivity(s, rotor.harmonics[h], forward[k], starboard[k], up[k], c);
                    level.push_back(20.0 * std::log10(std::abs(a)));
                    phase.push_back(std::arg(a) * 180.0 / pi);
                    incoherent.push_back(78.0 + 3.0 * static_cast<double>(h));
                }
            put(source, array(source, "center", {xyz_dim}), {rotor.center[0], rotor.center[1], rotor.center[2]});
            put(source, scalar(source, "shaft_rate", NC_DOUBLE), rotor.sense * 2.0 * pi * hertz);
            check(nc_def_var(source, "harmonic", NC_INT, 1, &tone_dim, &harmonic_var), "harmonic");
            check(nc_put_var_int(source, harmonic_var, rotor.harmonics.data()), "harmonic");
            put(source, array(source, "frequency", {tone_dim}), frequency);
            put(source, array(source, "amplitude", {phi_dim, theta_dim, tone_dim}), level);
            put(source, array(source, "phase", {phi_dim, theta_dim, tone_dim}), phase);
            put(source, array(source, "incoherent_amplitude", {phi_dim, theta_dim, tone_dim}), incoherent);
        }
    }
    check(nc_close(file), "close");
    return 0;
}
