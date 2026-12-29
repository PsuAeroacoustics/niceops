#pragma once

// Minimal numeric CSV reader replacing D's std.csv csvReader!(double).
// Inputs in this project are pure numeric (trajectory states, observer
// lists), so no quoting/escaping support is needed.  Lines that contain a
// non-numeric field (e.g. file headers) are skipped.

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <fstream>
#include <initializer_list>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace niceops {

namespace detail {

// Strip a trailing carriage return so CRLF files parse.  Without this every
// row's last field carries a '\r', fails to convert, and the whole line is
// silently dropped as non-numeric -- a Windows-exported CSV would read as zero
// records rather than failing loudly.
inline void strip_carriage_return(std::string& line)
{
    if (!line.empty() && line.back() == '\r')
        line.pop_back();
}

// Whether a line holds nothing but white space.
inline bool blank(const std::string& line)
{
    return line.find_first_not_of(" \t\r\n\f\v") == std::string::npos;
}

// Split one line on commas into doubles, returning false if any field is not a
// number.  Both readers below parse rows identically, so they share this.
//
// Surrounding whitespace is not "junk": std::stod already skips what precedes a
// number, and rejecting only what follows it made the two ends behave
// differently for no reason.  Every shipped AC track pads on the left and so
// parsed anyway, while arrays/coyle_approach.csv pads on the right and had
// every one of its rows dropped -- a scattered-observer run that read zero
// observers and still exited 0.
inline bool parse_numeric_row(const std::string& line, std::vector<double>& row)
{
    row.clear();
    std::stringstream ss(line);
    std::string field;
    while (std::getline(ss, field, ','))
    {
        const auto last = field.find_last_not_of(" \t\r\n\f\v");
        if (last == std::string::npos)
            return false;
        field.erase(last + 1);
        try
        {
            std::size_t pos = 0;
            const double value = std::stod(field, &pos);
            if (pos != field.size())
                return false;
            row.push_back(value);
        }
        catch (const std::exception&)
        {
            return false;
        }
    }
    return !row.empty();
}

// A header line's names.  A comma inside parentheses belongs to the name, as in
// "Altitude (MSL, ft)": split there, the unit was lost and every column after it
// moved one place.
inline std::vector<std::string> split_header(const std::string& line)
{
    std::vector<std::string> names(1);
    for (std::size_t i = 0; i < line.size(); i++)
    {
        const std::size_t open = names.back().find_last_of("([");
        const bool inside = open != std::string::npos && names.back().find_first_of(")]", open) == std::string::npos
                && line.find_first_of(")]", i) < line.find_first_of("([", i);
        if (line[i] == ',' && !inside)
            names.emplace_back();
        else
            names.back().push_back(line[i]);
    }
    if (names.back().empty()) // as std::getline leaves a line's trailing comma
        names.pop_back();
    return names;
}

// Whether any field of a line is a number.  Above the first row of data that is
// what tells a broken row (one cell blank or mistyped) from a header or a units
// line, which hold none.
inline bool holds_a_number(const std::string& line)
{
    std::stringstream ss(line);
    std::string field;
    std::vector<double> value;
    while (std::getline(ss, field, ','))
        if (parse_numeric_row(field, value))
            return true;
    return false;
}

} // namespace detail

// What a read set aside.  A line of nothing but text above the first row of data
// is a header (or a units line under one) and is expected.  Any other line that
// did not parse is a broken row -- a typo, a cell left blank, a row cut off
// mid-field -- wherever it stands: dropped without a word it shifted every row
// after it up, or started the file late, and left the run to evaluate the rest.
struct CsvReport
{
    std::size_t dropped = 0;
    std::size_t first_dropped_line = 0; // 1-based, in the file
};

// skip_first_record mirrors D's csvReader!(double)(contents, null): passing a
// null header makes std.csv consume the first record as a header row and
// discard it, unconditionally -- even when it holds numbers.  Callers that
// port such a csvReader must pass true, or they will read one extra observer
// that the D original silently dropped.
inline std::vector<std::vector<double>> read_numeric_csv(const std::string& path,
        bool skip_first_record = false, CsvReport* report = nullptr)
{
    std::ifstream in(path);
    if (!in)
        throw std::runtime_error("Unable to open CSV file: " + path);
    std::vector<std::vector<double>> rows;
    std::string line;
    bool first = true;
    std::vector<double> row;
    std::size_t line_number = 0;
    while (std::getline(in, line))
    {
        line_number++;
        detail::strip_carriage_return(line);
        if (line.empty())
            continue;
        if (first && skip_first_record)
        {
            first = false;
            continue;
        }
        first = false;
        if (detail::parse_numeric_row(line, row))
        {
            rows.push_back(row);
        }
        else if (report && (!rows.empty() || detail::holds_a_number(line)))
        {
            if (report->dropped++ == 0)
                report->first_dropped_line = line_number;
        }
    }
    return rows;
}

// A CSV whose first line names its columns, rather than fixing their order.
//
// The 27-column NASA/FAA AC state format is positional and stays that way, but
// the simpler trajectory formats are meant to be produced by whatever a mission
// planner already has, so they are read by column name instead -- any order,
// and only the columns that file actually carries.
struct LabeledCsv
{
    static constexpr std::size_t npos = static_cast<std::size_t>(-1);

    std::vector<std::string> header;
    std::vector<std::vector<double>> rows;

    // Whether column `index` answers to any of `names`, as column() matches.
    bool column_matches(std::size_t index, const std::vector<const char*>& names) const
    {
        const std::string field = normalize(header[index]);
        for (const char* name : names)
            if (field == normalize(name))
                return true;
        return false;
    }

    // Index of the first column whose name matches any of `names`, or npos.
    // Both sides are normalized first (see normalize below), so "Latitude",
    // " lat (deg) " and "LAT" all find the same column.
    std::size_t column(const std::vector<const char*>& names) const
    {
        for (std::size_t i = 0; i < header.size(); i++)
            if (column_matches(i, names))
                return i;
        return npos;
    }

    // The unit a header declares for column `index`, lower-cased: the first word
    // inside its parentheses or brackets ("Alt (ft)" gives "ft", "Climb Rate
    // [fpm]" gives "fpm", "Altitude (m MSL)" gives "m"), or empty when it
    // declares none.  normalize() discards it so that the name matches, which
    // left every declared unit unchecked.
    std::string unit_token(std::size_t index) const
    {
        std::string token = unit_label(index);
        token.erase(0, token.find_first_not_of(" \t"));
        token.erase(std::min(token.size(), token.find_first_of(" \t")));
        std::transform(token.begin(), token.end(), token.begin(),
                [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        return token;
    }

    // Everything a header says inside its parentheses or brackets ("MSL ft"),
    // or empty.  The unit can be any word of it (unit_label.hpp reads it).
    std::string unit_label(std::size_t index) const
    {
        const std::string& field = header[index];
        const auto open = field.find_first_of("([");
        if (open == std::string::npos)
            return "";
        return field.substr(open + 1, std::min(field.find_first_of(")]", open), field.size()) - open - 1);
    }

    // Lower-case, drop any parenthesized or bracketed unit, and keep only
    // letters and digits.  That makes "Alt (ft)", "alt_ft" and "ALT" one name,
    // without the alias lists having to spell every punctuation variant.
    static std::string normalize(const std::string& field)
    {
        std::string out;
        for (char c : field)
        {
            if (c == '(' || c == '[')
                break;
            const unsigned char u = static_cast<unsigned char>(c);
            if (std::isalnum(u))
                out.push_back(static_cast<char>(std::tolower(u)));
        }
        return out;
    }
};

// Read `path` as a labeled CSV: the first line not blank names the columns and
// every fully numeric line after it is a row.  Non-numeric lines are dropped as
// read_numeric_csv drops them, so a file with a units line under its header
// still reads.
inline LabeledCsv read_labeled_csv(std::istream& in, CsvReport* report = nullptr)
{
    LabeledCsv csv;
    std::string line;
    bool first = true;
    std::vector<double> row;
    std::size_t line_number = 0;
    while (std::getline(in, line))
    {
        line_number++;
        detail::strip_carriage_return(line);
        if (detail::blank(line))
            continue;
        if (first)
        {
            first = false;
            csv.header = detail::split_header(line);
            continue;
        }
        if (detail::parse_numeric_row(line, row))
        {
            csv.rows.push_back(row);
        }
        else if (report && (!csv.rows.empty() || detail::holds_a_number(line)))
        {
            if (report->dropped++ == 0)
                report->first_dropped_line = line_number;
        }
    }
    return csv;
}

inline LabeledCsv read_labeled_csv(const std::string& path, CsvReport* report = nullptr)
{
    std::ifstream in(path);
    if (!in)
        throw std::runtime_error("Unable to open CSV file: " + path);
    return read_labeled_csv(in, report);
}

} // namespace niceops
