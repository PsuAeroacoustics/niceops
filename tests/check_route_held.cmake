# niceops_route with limits.monotone from a start below the top of the altitude range, scored only at points well
# before the landing: the quiet routes hold the start's altitude over them, which caps every later one, so no
# wider range would take them higher.  The report names that
# cap (held_by_route), not an end of the planner's range, and no relaxation widens the range's top.
#   -DROUTE -DOUT
cmake_minimum_required(VERSION 3.19)

file(REMOVE_RECURSE ${OUT})
file(READ tests/data/route_problem.json problem)
string(JSON problem SET "${problem}" start alt_ft 1700)
string(JSON problem SET "${problem}" limits monotone true)
string(JSON problem SET "${problem}" fixes corridor_m 200)
string(JSON problem SET "${problem}" observers "\"${OUT}/points.csv\"")
file(WRITE ${OUT}/points.csv "name,lat,lon,weight\na,40.003,-75.08,1\nb,39.997,-75.07,1\nc,40.003,-75.06,1\n")
string(JSON problem SET "${problem}" search
  "{\"seed\": 1, \"evaluations\": 300, \"seeds\": 2, \"finalists\": 1, \"polish\": 100, \"sensitivity\": 20}")
file(WRITE ${OUT}/problem.json "${problem}")
execute_process(COMMAND ${ROUTE} ${OUT}/problem.json -o ${OUT} -- -d databases/B407_fixed_load_factor.nod
    -v databases/B407.json --no-spectral -L warn RESULT_VARIABLE status OUTPUT_QUIET ERROR_VARIABLE err)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "niceops_route failed (${status}): ${err}")
endif()
file(READ ${OUT}/report.json report)
string(JSON ends GET "${report}" finalists 0 at_range_ends)
string(JSON relaxed GET "${report}" finalists 0 relaxations)
if(ends MATCHES "altitude")
  message(FATAL_ERROR "an altitude the start holds is reported at the end of the planner's range: ${ends}")
endif()
if(relaxed MATCHES "altitude range top")
  message(FATAL_ERROR "a range that holds nothing was widened: ${relaxed}")
endif()
string(JSON held GET "${report}" finalists 0 held_by_route)
if(NOT held MATCHES "altitude" OR NOT held MATCHES "limits.monotone: the altitude flown before it")
  message(FATAL_ERROR "the report does not name what holds the altitude, so this may test nothing: ${held}")
endif()
