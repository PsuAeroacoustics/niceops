#pragma once

// What a file's unit labels mean: "ft", "metres", "km" as lengths, "m/s",
// "feet per minute", "kt" as speeds.  One list for every reader that checks a
// header against --units, so that a spelling one refuses no other lets through.

#include <cctype>
#include <optional>
#include <string>
#include <vector>

#include "constants.hpp"

namespace niceops {

// The words of a label, lower-cased: runs of letters and digits, so "m/s" is
// {m, s} and "MSL, ft" is {msl, ft}.
inline std::vector<std::string> label_words(const std::string& label)
{
    std::vector<std::string> words(1);
    for (const char c : label)
    {
        const auto u = static_cast<unsigned char>(c);
        if (std::isalnum(u))
            words.back().push_back(static_cast<char>(std::tolower(u)));
        else if (!words.back().empty())
            words.emplace_back();
    }
    if (words.back().empty())
        words.pop_back();
    return words;
}

// One of the length `word` (lower case) names, in meters, or nothing.  "in" is
// left out: "(in feet)" is not a length in inches.
inline std::optional<double> length_unit_meters(const std::string& word)
{
    struct Spelling
    {
        const char* word;
        double meters;
    };
    static constexpr Spelling spellings[] = {{"m", 1.0}, {"meter", 1.0}, {"meters", 1.0}, {"metre", 1.0},
            {"metres", 1.0}, {"ft", ft2m}, {"feet", ft2m}, {"foot", ft2m}, {"km", 1000.0}, {"kilometer", 1000.0},
            {"kilometers", 1000.0}, {"kilometre", 1000.0}, {"kilometres", 1000.0}, {"kft", 1000.0 * ft2m},
            {"cm", 0.01}, {"mm", 0.001}, {"inch", ft2m / 12.0}, {"inches", ft2m / 12.0}, {"yd", 3.0 * ft2m},
            {"yds", 3.0 * ft2m}, {"yard", 3.0 * ft2m}, {"yards", 3.0 * ft2m}, {"mi", 5280.0 * ft2m},
            {"mile", 5280.0 * ft2m}, {"miles", 5280.0 * ft2m}, {"nm", 1852.0}, {"nmi", 1852.0}};
    for (const auto& s : spellings)
        if (word == s.word)
            return s.meters;
    return std::nullopt;
}

// Whether the length `word` names is `unit`.
inline bool names_unit(const std::string& word, LengthUnit unit)
{
    return length_unit_meters(word) == unit.to_meters;
}

// The first word of a height's label that names a length other than `unit`
// ("MSL ft" under meters gives "ft"), or nothing.  Words that name no length
// ("AGL", "WGS84") pass.
inline std::optional<std::string> conflicting_length(const std::string& label, LengthUnit unit)
{
    for (const auto& word : label_words(label))
        if (length_unit_meters(word) && !names_unit(word, unit))
            return word;
    return std::nullopt;
}

// The speed a label names, in m/s, or nothing: one word ("kt", "fpm"), or a
// length and the time it is covered in, however they are joined ("ft/min",
// "m s-1", "meters per second").
inline std::optional<double> speed_unit_mps(const std::string& label)
{
    struct Spelling
    {
        const char* word;
        double value;
    };
    static constexpr Spelling speeds[] = {{"kt", knot}, {"kts", knot}, {"kn", knot}, {"knot", knot}, {"knots", knot},
            {"mph", 5280.0 * ft2m / 3600.0}, {"kph", 1000.0 / 3600.0}, {"kmh", 1000.0 / 3600.0},
            {"kmph", 1000.0 / 3600.0}, {"fpm", ft2m / 60.0}, {"fps", ft2m}, {"mps", 1.0}, {"ms", 1.0}};
    static constexpr Spelling times[] = {{"s", 1.0}, {"sec", 1.0}, {"second", 1.0}, {"seconds", 1.0}, {"min", 60.0},
            {"minute", 60.0}, {"minutes", 60.0}, {"h", 3600.0}, {"hr", 3600.0}, {"hour", 3600.0}, {"hours", 3600.0}};
    std::optional<double> length;
    for (const auto& word : label_words(label))
    {
        for (const auto& s : speeds)
            if (word == s.word)
                return s.value;
        if (length)
            for (const auto& t : times)
                if (word == t.word)
                    return *length / t.value;
        if (const auto meters = length_unit_meters(word))
            length = meters;
    }
    return std::nullopt;
}

} // namespace niceops
