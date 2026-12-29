#include "propagation_table.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <sstream>
#include <limits>
#include <stdexcept>

#include <netcdf.h>

#include "ground_effect.hpp"
#include "util/logger.hpp"
#include "util/netcdf.hpp"
#include "util/paths.hpp"

namespace niceops {

namespace {

constexpr const char* axis_names[5] = {"bearing", "source_height", "receiver_height", "range", "band"};

void check_axes(const PropagationTable::Axes& axes, std::size_t values)
{
    auto ascending = [](const std::vector<double>& v) {
        for (std::size_t k = 1; k < v.size(); k++)
            if (!(v[k] > v[k - 1]))
                return false;
        return !v.empty() && std::all_of(v.begin(), v.end(), [](double x) { return std::isfinite(x); });
    };
    if (!ascending(axes.source_heights) || !ascending(axes.receiver_heights) || !ascending(axes.ranges)
            || !ascending(axes.bands))
        throw std::invalid_argument("propagation table: the height, range and band axes must be finite "
                                    "and ascend");
    const std::size_t n = axes.bearings.size();
    if (n == 0)
        throw std::invalid_argument("propagation table: no bearings");
    for (std::size_t k = 0; k < n; k++)
        if (std::abs(axes.bearings[k] - 360.0 * static_cast<double>(k) / static_cast<double>(n)) > 1e-9)
            throw std::invalid_argument("propagation table: bearings must be uniform from 0 over 360 degrees");
    const std::size_t expected = n * axes.source_heights.size() * axes.receiver_heights.size()
            * axes.ranges.size() * axes.bands.size();
    if (values != expected)
        throw std::invalid_argument("propagation table: the values do not fill the axes");
}

PropagationTable::AxisLocator make_locator(const std::vector<double>& axis)
{
    PropagationTable::AxisLocator locator;
    const std::size_t n = axis.size();
    if (n < 3)
        return locator;
    const double step = (axis.back() - axis.front()) / static_cast<double>(n - 1);
    for (std::size_t k = 0; k < n; k++)
        if (std::abs(axis[k] - (axis.front() + step * static_cast<double>(k))) > 0.1 * step)
            return locator;
    locator.uniform = true;
    locator.inverse_step = 1.0 / step;
    return locator;
}

// The cell of an ascending axis that holds x, and the weight of its upper
// end; false outside the axis.  A one-point axis holds only its point.  The
// cell is the last one whose lower knot is at or below x (the last cell, for
// the axis's own end), found by arithmetic on an even axis and corrected
// against the knots, so it is the binary search's cell either way.
bool locate(const std::vector<double>& axis, const PropagationTable::AxisLocator& locator, double x,
        std::size_t& lower, double& fraction)
{
    const std::size_t n = axis.size();
    if (n == 1)
    {
        lower = 0;
        fraction = 0.0;
        return std::abs(x - axis[0]) <= 1e-6 * std::max(1.0, std::abs(axis[0]));
    }
    if (!(x >= axis.front()) || !(x <= axis.back()))
        return false;
    if (locator.uniform)
    {
        std::size_t k = std::min(static_cast<std::size_t>((x - axis.front()) * locator.inverse_step), n - 2);
        while (k > 0 && axis[k] > x)
            k--;
        while (k + 2 < n && axis[k + 1] <= x)
            k++;
        lower = k;
    }
    else
    {
        const auto upper = std::upper_bound(axis.begin(), axis.end(), x);
        lower = std::min(static_cast<std::size_t>(upper - axis.begin()), n - 1) - 1;
    }
    fraction = (x - axis[lower]) / (axis[lower + 1] - axis[lower]);
    return true;
}

void nc_check(int status, const std::string& what, const std::string& path)
{
    if (status != NC_NOERR)
        input_error("Propagation table ", path, ": ", what, " (", nc_strerror(status), ").");
}

} // namespace

PropagationTable::PropagationTable(Axes axes, std::vector<double> values, std::string method,
        bool includes_absorption, std::map<std::string, std::string> provenance)
    : axes_(std::move(axes))
    , values_(std::move(values))
    , method_(std::move(method))
    , includes_absorption_(includes_absorption)
    , provenance_(std::move(provenance))
{
    check_axes(axes_, values_.size());
    source_locator_ = make_locator(axes_.source_heights);
    receiver_locator_ = make_locator(axes_.receiver_heights);
    range_locator_ = make_locator(axes_.ranges);
}

void PropagationTable::save(const std::string& path) const
{
    ensure_parent_directory(path);
    int ncid = 0;
    nc_check(nc_create(path.c_str(), NC_CLOBBER | NC_NETCDF4, &ncid), "cannot create it", path);
    const std::vector<double>* axes[5] = {&axes_.bearings, &axes_.source_heights, &axes_.receiver_heights,
            &axes_.ranges, &axes_.bands};
    const char* units[5] = {"degrees", "m", "m", "m", "Hz"};
    int dims[5] = {};
    int coordinates[5] = {};
    for (int k = 0; k < 5; k++)
    {
        nc_check(nc_def_dim(ncid, axis_names[k], axes[k]->size(), &dims[k]), "defining a dimension", path);
        nc_check(nc_def_var(ncid, axis_names[k], NC_DOUBLE, 1, &dims[k], &coordinates[k]), "defining an axis",
                path);
        nc_put_att_text(ncid, coordinates[k], "units", std::string(units[k]).size(), units[k]);
    }
    int level = 0;
    nc_check(nc_def_var(ncid, "relative_level", NC_DOUBLE, 5, dims, &level), "defining the values", path);
    const std::string level_units = "dB re free field at the straight-line distance; NaN where there is no value";
    nc_put_att_text(ncid, level, "units", level_units.size(), level_units.c_str());
    const int version = format_version;
    nc_put_att_int(ncid, NC_GLOBAL, "propagation_table_version", NC_INT, 1, &version);
    const int absorption = includes_absorption_ ? 1 : 0;
    nc_put_att_int(ncid, NC_GLOBAL, "includes_absorption", NC_INT, 1, &absorption);
    nc_put_att_text(ncid, NC_GLOBAL, "method", method_.size(), method_.c_str());
    const std::string bearing_note = "compass bearing the sound travels toward, source to observer";
    nc_put_att_text(ncid, NC_GLOBAL, "bearing_convention", bearing_note.size(), bearing_note.c_str());
    for (const auto& [key, value] : provenance_)
        nc_put_att_text(ncid, NC_GLOBAL, ("provenance_" + key).c_str(), value.size(), value.c_str());
    nc_check(nc_enddef(ncid), "ending its definition", path);
    for (int k = 0; k < 5; k++)
        nc_check(nc_put_var_double(ncid, coordinates[k], axes[k]->data()), "writing an axis", path);
    nc_check(nc_put_var_double(ncid, level, values_.data()), "writing the values", path);
    nc_check(nc_close(ncid), "closing it", path);
}

PropagationTable PropagationTable::load(const std::string& path)
{
    int ncid = 0;
    if (nc_open(path.c_str(), NC_NOWRITE, &ncid) != NC_NOERR)
        input_error("Cannot open propagation table ", path, ".");
    struct Closer
    {
        int id;
        ~Closer()
        {
            nc_close(id);
        }
    } closer {ncid};

    int version = 0;
    switch (netcdf::single_value(ncid, NC_GLOBAL, "propagation_table_version", version))
    {
    case netcdf::Single::missing:
        input_error("Propagation table ", path, " has no propagation_table_version attribute: it is not "
                                                "one, or it predates the format.");
    case netcdf::Single::not_one_number:
        input_error("Propagation table ", path, ": propagation_table_version must be one integer.");
    case netcdf::Single::ok:
        break;
    }
    if (version != format_version)
        input_error("Propagation table ", path, " is format version ", version, "; this build reads ",
                format_version, ".");

    Axes axes;
    std::vector<double>* targets[5] = {&axes.bearings, &axes.source_heights, &axes.receiver_heights,
            &axes.ranges, &axes.bands};
    for (int k = 0; k < 5; k++)
    {
        int var = 0;
        if (nc_inq_varid(ncid, axis_names[k], &var) != NC_NOERR)
            input_error("Propagation table ", path, " has no '", axis_names[k], "' axis.");
        // Along its own dimension, so that relative_level's shape is the axes'.
        if (netcdf::dimension_names(ncid, var) != std::vector<std::string> {axis_names[k]})
            input_error("Propagation table ", path, ": the '", axis_names[k], "' axis must run along its own "
                                                    "dimension, and only that.");
        auto values = netcdf::read_doubles(ncid, var);
        if (!values)
            input_error("Propagation table ", path, ": cannot read the '", axis_names[k], "' axis.");
        *targets[k] = std::move(*values);
    }
    int level = 0;
    if (nc_inq_varid(ncid, "relative_level", &level) != NC_NOERR)
        input_error("Propagation table ", path, " has no 'relative_level' variable.");
    if (netcdf::dimension_names(ncid, level) != std::vector<std::string>(axis_names, axis_names + 5))
        input_error("Propagation table ", path, ": relative_level must be dimensioned (bearing, source_height, "
                                                "receiver_height, range, band).");
    auto values = netcdf::read_doubles(ncid, level);
    if (!values)
        input_error("Propagation table ", path, ": cannot read relative_level.");

    auto text = [&](const std::string& name) {
        std::size_t length = 0;
        if (nc_inq_attlen(ncid, NC_GLOBAL, name.c_str(), &length) != NC_NOERR)
            return std::string();
        std::string value(length, '\0');
        nc_get_att_text(ncid, NC_GLOBAL, name.c_str(), value.data());
        return value;
    };
    int absorption = 0;
    if (netcdf::single_value(ncid, NC_GLOBAL, "includes_absorption", absorption) == netcdf::Single::not_one_number)
        input_error("Propagation table ", path, ": includes_absorption must be one integer.");
    std::map<std::string, std::string> provenance;
    int attributes = 0;
    nc_inq_natts(ncid, &attributes);
    for (int k = 0; k < attributes; k++)
    {
        char name[NC_MAX_NAME + 1] = {};
        nc_inq_attname(ncid, NC_GLOBAL, k, name);
        const std::string key(name);
        if (key.rfind("provenance_", 0) == 0)
            provenance[key.substr(11)] = text(key);
    }
    try
    {
        return PropagationTable(std::move(axes), std::move(*values), text("method"), absorption != 0,
                std::move(provenance));
    }
    catch (const std::invalid_argument& e)
    {
        input_error("Propagation table ", path, ": ", e.what(), ".");
    }
}

PropagationTable::BandMap PropagationTable::match_bands(const std::vector<double>& run_bands,
        std::size_t first_band, std::size_t last_band) const
{
    last_band = std::min(last_band, run_bands.size());
    BandMap map;
    map.first = first_band;
    map.last = last_band;
    map.column.assign(run_bands.size(), 0);
    std::string missing;
    for (std::size_t band = first_band; band < last_band; band++)
    {
        const auto& table = axes_.bands;
        const auto nearest = std::min_element(table.begin(), table.end(), [&](double a, double b) {
            return std::abs(std::log(a / run_bands[band])) < std::abs(std::log(b / run_bands[band]));
        });
        if (std::abs(*nearest / run_bands[band] - 1.0) > 0.005)
            missing += (missing.empty() ? "" : ", ") + std::to_string(run_bands[band]);
        map.column[band] = static_cast<std::size_t>(nearest - table.begin());
    }
    if (!missing.empty())
        throw std::runtime_error("the propagation table has no band at " + missing
                + " Hz, which the run's band limits include");
    return map;
}

bool PropagationTable::covers_receiver(double height) const
{
    std::size_t lower = 0;
    double fraction = 0.0;
    return locate(axes_.receiver_heights, receiver_locator_, height, lower, fraction);
}

bool PropagationTable::lookup(double bearing_degrees, double source_height, double receiver_height, double range,
        const BandMap& bands, double* out) const
{
    std::size_t s0 = 0, h0 = 0, r0 = 0;
    double fs = 0.0, fh = 0.0, fr = 0.0;
    if (!locate(axes_.source_heights, source_locator_, source_height, s0, fs)
            || !locate(axes_.receiver_heights, receiver_locator_, receiver_height, h0, fh)
            || !locate(axes_.ranges, range_locator_, range, r0, fr))
        return false;
    // Bearing: periodic, uniform.
    const std::size_t nb = axes_.bearings.size();
    std::size_t b0 = 0, b1 = 0;
    double fb = 0.0;
    if (nb > 1)
    {
        // fmod is the identity on [0, 360), which is nearly every call.
        double u = bearing_degrees >= 0.0 && bearing_degrees < 360.0 ? bearing_degrees
                                                                      : std::fmod(bearing_degrees, 360.0);
        if (u < 0.0)
            u += 360.0;
        u *= static_cast<double>(nb) / 360.0;
        b0 = std::min(static_cast<std::size_t>(u), nb - 1);
        fb = u - static_cast<double>(b0);
        b1 = (b0 + 1) % nb;
    }
    // The sixteen corners and their weights; a corner of zero weight is not
    // read, so a NaN just past a point that lies on the grid does not spoil it.
    struct Corner
    {
        std::size_t offset;
        double weight;
    };
    Corner corners[16];
    int used = 0;
    const std::size_t bearing_index[2] = {b0, b1};
    const double bearing_weight[2] = {1.0 - fb, fb};
    const double source_weight[2] = {1.0 - fs, fs};
    const double receiver_weight[2] = {1.0 - fh, fh};
    const double range_weight[2] = {1.0 - fr, fr};
    const std::size_t nbands = axes_.bands.size();
    for (int b = 0; b < 2; b++)
        for (int s = 0; s < 2; s++)
            for (int h = 0; h < 2; h++)
                for (int r = 0; r < 2; r++)
                {
                    const double weight = bearing_weight[b] * source_weight[s] * receiver_weight[h] * range_weight[r];
                    if (weight == 0.0)
                        continue;
                    corners[used++] = {index(bearing_index[b], s0 + s, h0 + h, r0 + r) * nbands, weight};
                }
    // Accumulate four bands together, reusing each corner's address and weight.
    // Each band's additions retain their original order; independent sums let
    // the compiler overlap/vectorize them without reassociating the reduction.
    std::size_t band = bands.first;
    for (; band < bands.last && bands.last - band >= 4; band += 4)
    {
        const std::size_t c0 = bands.column[band], c1 = bands.column[band + 1];
        const std::size_t c2 = bands.column[band + 2], c3 = bands.column[band + 3];
        double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
        for (int c = 0; c < used; c++)
        {
            const double* row = values_.data() + corners[c].offset;
            const double weight = corners[c].weight;
            s0 += weight * row[c0];
            s1 += weight * row[c1];
            s2 += weight * row[c2];
            s3 += weight * row[c3];
        }
        // Keep the same write/failure order as the scalar path.
        const double sums[4] = {s0, s1, s2, s3};
        for (std::size_t k = 0; k < 4; k++)
        {
            if (!std::isfinite(sums[k]))
                return false;
            out[band + k] = sums[k];
        }
    }
    for (; band < bands.last; band++)
    {
        const std::size_t column = bands.column[band];
        double sum = 0.0;
        for (int c = 0; c < used; c++)
            sum += corners[c].weight * values_[corners[c].offset + column];
        if (!std::isfinite(sum))
            return false;
        out[band] = sum;
    }
    return true;
}

std::vector<double> PropagationTable::max_power_ratio(const BandMap& bands) const
{
    std::vector<double> ratio(bands.column.size(), 1.0);
    const std::size_t nbands = axes_.bands.size();
    const std::size_t cells = values_.size() / nbands;
    for (std::size_t band = bands.first; band < bands.last; band++)
    {
        double largest = -std::numeric_limits<double>::infinity();
        for (std::size_t cell = 0; cell < cells; cell++)
        {
            const double v = values_[cell * nbands + bands.column[band]];
            if (std::isfinite(v))
                largest = std::max(largest, v);
        }
        ratio[band] = std::max(1.0, std::pow(10.0, 0.1 * largest));
    }
    return ratio;
}

TableCoherence table_coherence(const std::map<std::string, std::string>& provenance)
{
    auto number = [&](const char* key) {
        const auto found = provenance.find(key);
        return found == provenance.end() ? 0.0 : std::strtod(found->second.c_str(), nullptr);
    };
    TableCoherence coherence;
    coherence.roughness = number("roughness_m");
    const auto model = provenance.find("turbulence_model");
    if (model != provenance.end())
    {
        coherence.model = model->second;
        coherence.value = number(model->second == "chessell" ? "turbulence" : "gamma_t");
    }
    else if (const auto gamma_t = provenance.find("gamma_t"); gamma_t != provenance.end())
    {
        // A turbulent PE table built before the record, which wrote gamma_t
        // with std::to_string's six decimals: "0.000000" is turbulent too.
        coherence.model = "phase_screens";
        coherence.value = number("gamma_t");
        coherence.rounded_gamma_t = gamma_t->second;
        return coherence;
    }
    if (coherence.model != "none" && !(coherence.value > 0.0))
        coherence = TableCoherence {"none", 0.0, coherence.roughness, {}};
    return coherence;
}

std::string coherence_mismatch(const TableCoherence& run, const TableCoherence& table)
{
    auto same = [](double a, double b) { return std::abs(a - b) <= 1e-9 * std::max(std::abs(a), std::abs(b)); };
    bool same_turbulence = run.model == table.model
            || (run.model == "harmonoise" && table.model == "phase_screens");
    if (same_turbulence && run.model != "none")
    {
        if (!table.rounded_gamma_t.empty())
        {
            char text[32];
            std::snprintf(text, sizeof text, "%f", run.value);
            same_turbulence = table.rounded_gamma_t == text;
        }
        else
            same_turbulence = same(run.value, table.value);
    }
    const bool same_roughness = same(run.roughness, table.roughness);
    if (same_turbulence && same_roughness)
        return {};
    auto describe = [](const TableCoherence& c) {
        std::ostringstream text;
        if (c.model == "none")
            text << "still air";
        else if (c.model == "chessell")
            text << "Chessell turbulence " << c.value << " rad s/sqrt(m)";
        else if (!c.rounded_gamma_t.empty())
            text << "PE phase screens, gamma_t " << c.rounded_gamma_t << " m^-2/3 (recorded to six decimals)";
        else
            text << (c.model == "harmonoise" ? "HARMONOISE turbulence" : "PE phase screens") << ", gamma_t " << c.value
                 << " m^-2/3";
        text << ", roughness " << c.roughness << " m";
        return text.str();
    };
    return "the table was built with " + describe(table) + ", and its pairs take that; the run's " + describe(run)
            + " reaches only the pairs it does not cover and plate microphones' offset from bare ground";
}

TableCoherence ground_coherence(const GroundModel& ground)
{
    TableCoherence coherence;
    if (ground.turbulence_model == TurbulenceModel::chessell && ground.turbulence > 0.0)
        coherence = {"chessell", ground.turbulence, 0.0, {}};
    else if (ground.turbulence_model == TurbulenceModel::harmonoise && ground.gamma_t > 0.0)
        coherence = {"harmonoise", ground.gamma_t, 0.0, {}};
    coherence.roughness = ground.roughness;
    return coherence;
}

std::string exact_text(double value)
{
    char text[32];
    std::snprintf(text, sizeof text, "%.17g", value);
    return text;
}

namespace {

// A ground as a table's "ground" text gives it, less what its model does not read.
struct RecordedGround
{
    std::string model;
    double flow_resistance = 0.0, porosity_rate = 0.0, layer_depth = 0.0;

    bool operator==(const RecordedGround& other) const
    {
        const auto same = [](double a, double b) { return std::abs(a - b) <= 1e-9 * std::max(std::abs(a), std::abs(b)); };
        return model == other.model && same(flow_resistance, other.flow_resistance)
                && (model != "variable_porosity" || same(porosity_rate, other.porosity_rate))
                && (model != "delany_bazley_layer" || same(layer_depth, other.layer_depth));
    }
    std::string text() const
    {
        std::ostringstream out;
        out << model << ", flow resistance " << flow_resistance << " kPa s/m^2";
        if (model == "variable_porosity")
            out << ", porosity rate " << porosity_rate << " /m";
        if (model == "delany_bazley_layer")
            out << ", layer depth " << layer_depth << " m";
        return out.str();
    }
};

} // namespace

void record_ground(std::map<std::string, std::string>& provenance, const GroundModel& ground)
{
    const std::string model = to_string(ground.impedance_model);
    provenance["ground"] = model + ", flow resistance " + std::to_string(ground.flow_resistance)
            + " kPa s/m^2, porosity rate " + std::to_string(ground.porosity_rate) + " /m, layer depth "
            + std::to_string(ground.layer_depth) + " m";
    provenance["ground_impedance_model"] = model;
    provenance["ground_flow_resistance_kPa_s_m2"] = exact_text(ground.flow_resistance);
    provenance["ground_porosity_rate_per_m"] = exact_text(ground.porosity_rate);
    provenance["ground_layer_depth_m"] = exact_text(ground.layer_depth);
}

std::string ground_mismatch(const GroundModel& ground, const std::map<std::string, std::string>& provenance)
{
    RecordedGround run {to_string(ground.impedance_model), ground.flow_resistance, ground.porosity_rate,
            ground.layer_depth};
    RecordedGround table;
    const auto number = [&](const char* key) {
        const auto found = provenance.find(key);
        return found == provenance.end() ? std::numeric_limits<double>::quiet_NaN()
                                         : std::strtod(found->second.c_str(), nullptr);
    };
    if (const auto model = provenance.find("ground_impedance_model"); model != provenance.end())
        table = {model->second, number("ground_flow_resistance_kPa_s_m2"), number("ground_porosity_rate_per_m"),
                number("ground_layer_depth_m")};
    else if (const auto text = provenance.find("ground"); text != provenance.end())
    {
        char name[64] = {};
        if (std::sscanf(text->second.c_str(),
                    "%63[a-z_], flow resistance %lf kPa s/m^2, porosity rate %lf /m, layer depth %lf m", name,
                    &table.flow_resistance, &table.porosity_rate, &table.layer_depth) != 4)
            return {};
        table.model = name;
        for (double* value : {&run.flow_resistance, &run.porosity_rate, &run.layer_depth})
            *value = std::strtod(std::to_string(*value).c_str(), nullptr);
    }
    else
        return {};
    if (run == table)
        return {};
    return "the table was built over " + table.text() + ", and its pairs take that; the run's ground (" + run.text()
            + ") reaches only the pairs it does not cover and plate microphones' offset from bare ground";
}

void record_coherence(std::map<std::string, std::string>& provenance, const TableCoherence& coherence)
{
    if (coherence.model != "none")
    {
        provenance["turbulence_model"] = coherence.model;
        provenance[coherence.model == "chessell" ? "turbulence" : "gamma_t"] = exact_text(coherence.value);
    }
    if (coherence.roughness > 0.0)
        provenance["roughness_m"] = exact_text(coherence.roughness);
}

} // namespace niceops
