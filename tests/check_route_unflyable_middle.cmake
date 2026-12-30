# niceops_route on a problem with no baseline whose middle of the ranges fly() refuses (it misses a fix's
# speed): the search runs, where it once stopped with exit status 2 before any candidate, and names that
# refusal among its unflyable candidates.  Whether so small a search finds a route is the draw's luck, which
# differs between standard libraries, so exit status 1 (searched, none found) passes too.
#   -DROUTE -DOUT
cmake_minimum_required(VERSION 3.19)

file(REMOVE_RECURSE ${OUT})
execute_process(COMMAND ${ROUTE} tests/data/route_problem_unflyable_middle.json -o ${OUT} --
    -d databases/B407_fixed_load_factor.nod -v databases/B407.json --no-spectral -L warn
  RESULT_VARIABLE status OUTPUT_QUIET)
if(NOT status MATCHES "^[01]$" OR NOT EXISTS ${OUT}/report.json)
  message(FATAL_ERROR "niceops_route did not search (${status})")
endif()
file(READ ${OUT}/report.json report)
if(NOT report MATCHES "unflyable: misses a fix's speed")
  message(FATAL_ERROR "no candidate missed a fix's speed: the problem no longer tests this")
endif()
# Those are ranked by how far they miss, as the prescreen's are; the flat rank is the other unflyable ones'.
string(JSON unflyable GET "${report}" candidates unflyable)
string(JSON missed GET "${report}" candidates rejected_by "unflyable: misses a fix's speed")
math(EXPR others "${unflyable} - ${missed}")
file(STRINGS ${OUT}/history.csv flat REGEX "^[^,]*,[^,]*,[^,]*,[^,]*,1010000,")
list(LENGTH flat flat)
if(NOT flat EQUAL others)
  message(FATAL_ERROR "${flat} candidates have the flat rank, not the ${others} unflyable for other reasons")
endif()
if(NOT report MATCHES "leg speed change")
  message(FATAL_ERROR "the prescreen refused no leg's speed change")
endif()
