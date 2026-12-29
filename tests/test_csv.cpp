// Pins the header-consumption semantics of read_numeric_csv.
//
// D reads both the observer file and the trajectory CSV with
// csvReader!(double)(contents, null).  A null header argument makes std.csv
// consume the first record as a header and discard it UNCONDITIONALLY --
// including when that record holds perfectly good numbers.  The port must do
// the same, or a headerless observer file yields one more observer than the D
// original produced.  Verified against the D build: a 40-row headerless file
// gives 39 observers in both implementations.

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <unistd.h>

#include "atmosphere_profile.hpp"
#include "building_input.hpp"
#include "util/csv.hpp"

using namespace niceops;

namespace {

// Minimal scoped temp file so the test leaves nothing behind.
struct TempCsv
{
    std::string path;
    explicit TempCsv(const std::string& contents)
    {
        // mkstemp rather than tmpnam: tmpnam is deprecated and races.
        char pattern[] = "/tmp/niceops_test_XXXXXX";
        const int fd = ::mkstemp(pattern);
        REQUIRE(fd != -1);
        ::close(fd);
        path = pattern;
        std::ofstream out(path);
        out << contents;
    }
    ~TempCsv()
    {
        std::remove(path.c_str());
    }
};

} // namespace

TEST_CASE("read_numeric_csv skips a text header either way", "[csv]")
{
    TempCsv f("x,y,z\n1.0,2.0,3.0\n4.0,5.0,6.0\n");
    // Non-numeric lines are dropped regardless of the flag, so both agree here.
    REQUIRE(read_numeric_csv(f.path, false).size() == 2);
    REQUIRE(read_numeric_csv(f.path, true).size() == 2);
}

TEST_CASE("read_numeric_csv drops a numeric first record only when asked", "[csv]")
{
    TempCsv f("1.0,2.0,3.0\n4.0,5.0,6.0\n7.0,8.0,9.0\n");

    // Without the flag every numeric row is data.
    auto all = read_numeric_csv(f.path, false);
    REQUIRE(all.size() == 3);
    REQUIRE(all[0][0] == 1.0);

    // With it, the first record is eaten as a header -- this is the D
    // behavior the observer and trajectory readers must reproduce.
    auto skipped = read_numeric_csv(f.path, true);
    REQUIRE(skipped.size() == 2);
    REQUIRE(skipped[0][0] == 4.0);
}

TEST_CASE("read_numeric_csv defaults to keeping every numeric record", "[csv]")
{
    TempCsv f("1.0,2.0\n3.0,4.0\n");
    REQUIRE(read_numeric_csv(f.path).size() == 2);
}

TEST_CASE("read_numeric_csv tolerates CRLF line endings", "[csv]")
{
    // A Windows-exported CSV used to parse as zero records: the trailing '\r'
    // made each line's last field non-numeric, so every row was silently
    // dropped and the crash surfaced much later, in the acoustics.
    TempCsv f("x,y,z\r\n1.0,2.0,3.0\r\n4.0,5.0,6.0\r\n");
    auto rows = read_numeric_csv(f.path, /*skip_first_record=*/true);
    REQUIRE(rows.size() == 2);
    REQUIRE(rows[0][2] == 3.0);
    REQUIRE(rows[1][0] == 4.0);
}

TEST_CASE("Labeled CSV keeps its header and matches names loosely", "[csv]")
{
    // The simpler trajectory formats are read by column name, so whatever a
    // planner already exports can be used without being reordered -- but only
    // when the name is recognized, and the matching has to survive the ways a
    // spreadsheet decorates a header.
    const TempCsv file("Time (s), Latitude ,LONGITUDE,alt_ft,junk\n"
                       "0,39.8,-74.4,1000,x\n"
                       "1,39.81,-74.41,1100,y\n");
    const auto csv = read_labeled_csv(file.path);
    REQUIRE(csv.header.size() == 5);
    // The rows carry a non-numeric field, so they are dropped exactly as
    // read_numeric_csv drops them -- the header still parses.
    REQUIRE(csv.rows.empty());

    REQUIRE(csv.column({"time"}) == 0);
    REQUIRE(csv.column({"lat", "latitude"}) == 1);
    REQUIRE(csv.column({"lon", "longitude"}) == 2);
    REQUIRE(csv.column({"alt ft"}) == 3);
    // Not every spelling is a match, and that is the point: an unrecognized
    // altitude column fails the file rather than being guessed at.
    REQUIRE(csv.column({"alt m"}) == LabeledCsv::npos);
    REQUIRE(csv.column({"utcsec"}) == LabeledCsv::npos);

    // Normalization drops case, surrounding space, punctuation and a
    // parenthesized or bracketed unit.
    REQUIRE(LabeledCsv::normalize("  Alt (ft) ") == "alt");
    REQUIRE(LabeledCsv::normalize("alt_ft") == "altft");
    REQUIRE(LabeledCsv::normalize("V East [m/s]") == "veast");

    const TempCsv numeric("t,lat,lon,alt\n0,39.8,-74.4,1000\n1,39.81,-74.41,1100\n");
    const auto rows = read_labeled_csv(numeric.path);
    REQUIRE(rows.header.size() == 4);
    REQUIRE(rows.rows.size() == 2);
    REQUIRE(rows.rows[1][3] == 1100.0);
    // The same rows read_numeric_csv sees: one parser, one set of rows, so the
    // positional AC path is unchanged by being read through this.
    REQUIRE(read_numeric_csv(numeric.path, /*skip_first_record=*/true).size() == rows.rows.size());
}

TEST_CASE("fields padded with whitespace still parse", "[csv]")
{
    // std::stod already skips what precedes a number, so rejecting only what
    // follows it made the two ends behave differently.  Every shipped AC track
    // pads on the left and so parsed anyway; arrays/coyle_approach.csv pads on
    // the right and had every row dropped, leaving a scattered-observer run
    // that read zero observers and still exited 0.
    const TempCsv padded("id,x,y,z\n1 ,-794.12,-1928.64 ,10.69\n2 , -788.33 ,-1085.09,-1.08\n");
    const auto rows = read_numeric_csv(padded.path, /*skip_first_record=*/true);
    REQUIRE(rows.size() == 2);
    REQUIRE(rows[0].size() == 4);
    REQUIRE(rows[0][1] == Catch::Approx(-794.12));
    REQUIRE(rows[0][2] == Catch::Approx(-1928.64));
    REQUIRE(rows[1][1] == Catch::Approx(-788.33));

    // Genuinely non-numeric fields are still rejected, whitespace or not.
    const TempCsv junk("a,b\n1,2\n3, four \n");
    REQUIRE(read_numeric_csv(junk.path, /*skip_first_record=*/true).size() == 1);
}

TEST_CASE("the shipped scattered observer file reads", "[csv]")
{
    // It is the only scattered-observer set in the repository and was entirely
    // unreadable: every row is padded before its commas.
    const auto rows = read_numeric_csv("arrays/coyle_approach.csv", /*skip_first_record=*/true);
    REQUIRE(rows.size() > 24);
    for (const auto& row : rows)
        REQUIRE(row.size() == 4);
}

TEST_CASE("a text line after the data began is reported, a header is not", "[csv]")
{
    // A row that did not parse used to vanish: a typo removed an observer and
    // everything after it moved up one place.  A header, or a units line under
    // one, is above the first row of data and is expected.
    TempCsv header_only("x,y,z\n1,2,3\n4,5,6\n");
    CsvReport clean;
    REQUIRE(read_numeric_csv(header_only.path, false, &clean).size() == 2);
    REQUIRE(clean.dropped == 0);

    TempCsv units_line("x,y,z\nft,ft,ft\n1,2,3\n4,5,6\n");
    CsvReport units;
    REQUIRE(read_labeled_csv(units_line.path, &units).rows.size() == 2);
    REQUIRE(units.dropped == 0);

    TempCsv typo("x,y,z\n1,2,3\n4,5,6oo\n7,8,9\n10,x,12\n");
    CsvReport report;
    const auto rows = read_numeric_csv(typo.path, false, &report);
    REQUIRE(rows.size() == 2);
    REQUIRE(report.dropped == 2);
    REQUIRE(report.first_dropped_line == 3);

    CsvReport labeled;
    REQUIRE(read_labeled_csv(typo.path, &labeled).rows.size() == 2);
    REQUIRE(labeled.dropped == 2);
    REQUIRE(labeled.first_dropped_line == 3);
}

TEST_CASE("a broken row above the first good one is reported, not taken for a header", "[csv]")
{
    // A cell left blank until a sensor starts, or a mistyped first row: read as
    // header text, the file started late without a word (an SEL up to 33 dB low).
    for (const char* top : {"0,,39.8,-74.4\n1,,39.8,-74.4\n", "0,n/a,39.8,-74.4\n1,2o,39.8,-74.4\n"})
    {
        const TempCsv late(std::string("time,heading,lat,lon\n") + top + "2,210,39.8,-74.4\n");
        CsvReport report;
        REQUIRE(read_labeled_csv(late.path, &report).rows.size() == 1);
        CHECK(report.dropped == 2);
        CHECK(report.first_dropped_line == 2);
        CsvReport observers;
        read_numeric_csv(late.path, /*skip_first_record=*/true, &observers);
        CHECK(observers.dropped == 2);
        CHECK(observers.first_dropped_line == 2);
    }
    // Text alone above the data is still a header, however many lines of it.
    const TempCsv header("time,lat\ns,deg\n(UTC),\n1,39.8\n");
    CsvReport clean;
    REQUIRE(read_labeled_csv(header.path, &clean).rows.size() == 1);
    CHECK(clean.dropped == 0);
}

TEST_CASE("the readers name a broken first row", "[csv]")
{
    using Catch::Matchers::ContainsSubstring;
    // A building losing its first vertex became a triangle.
    const TempCsv vertex("building,x,y,height,absorption\n1,-4o,90,15,0.1\n1,40,90,15,0.1\n1,40,110,15,0.1\n"
                         "1,-40,110,15,0.1\n");
    CHECK_THROWS_WITH(read_numeric_rows(vertex.path, "buildings"), ContainsSubstring("line 2 is not a row of numbers"));
    // Text in every row used to say only that the file held no buildings.
    const TempCsv ids("building,x,y,height,absorption\nA1,-40,90,15,0.1\nA1,40,90,15,0.1\nA1,40,110,15,0.1\n");
    CHECK_THROWS_WITH(read_numeric_rows(ids.path, "buildings"), ContainsSubstring("line 2 is not a row of numbers"));
    // A profile losing its lowest level ran on the next one held to the ground.
    const TempCsv level("z,T_C,RH\n0,30,2o\n50,18,60\n100,17,60\n");
    CHECK_THROWS_WITH(read_atmosphere_profile(level.path, meters, 0.0),
            ContainsSubstring("line 2 is not a row of numbers"));
}

TEST_CASE("a length column may spell its unit out", "[csv][units]")
{
    // Only "ft" and "m" themselves were taken, so "width (feet)" was refused
    // under --units ft.
    const TempCsv spelled("width (feet),height (metres)\n1,2\n");
    const auto csv = read_labeled_csv(spelled.path);
    CHECK(length_column(csv, spelled.path, "ft", "width", true, true) == 0);
    CHECK(length_column(csv, spelled.path, "m", "height", true, true) == 1);
    CHECK_THROWS(length_column(csv, spelled.path, "m", "width", true, true));
}

TEST_CASE("a comma inside a header's parentheses belongs to the name", "[csv][units]")
{
    const TempCsv file("time,Altitude (MSL, ft),vE [ft/s, east],lat (deg,lon\n0,100,3,39.8,-74.4\n");
    const auto csv = read_labeled_csv(file.path);
    REQUIRE(csv.header.size() == 5); // the unclosed one does not swallow the line
    CHECK(csv.unit_label(1) == "MSL, ft");
    CHECK(csv.column({"ve"}) == 2);
    CHECK(csv.column({"lon"}) == 4);
}
