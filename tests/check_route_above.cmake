# niceops_route's metric "above" with the points' weights times 100,000 (44 million people in all):
# the same routes are searched and the same one found.  A candidate the limits refuse is ranked after
# every one they allow, however many people those are over.
#   -DROUTE -DOUT
cmake_minimum_required(VERSION 3.19)

file(REMOVE_RECURSE ${OUT})
file(READ tests/data/route_problem.json problem)
string(JSON problem SET "${problem}" metric "{\"kind\": \"above\", \"level\": \"sel\", \"threshold_db\": 72}")
string(JSON problem SET "${problem}" search
  "{\"seed\": 2, \"evaluations\": 96, \"finalists\": 1, \"polish\": 0, \"sensitivity\": 0}")
file(STRINGS tests/data/route_points.csv rows)
foreach(scale "" 00000)
  set(out ${OUT}/scale${scale})
  set(scaled "")
  foreach(row IN LISTS rows)
    if(row MATCHES "[0-9]$")
      string(APPEND row "${scale}")
    endif()
    string(APPEND scaled "${row}\n")
  endforeach()
  file(WRITE ${out}/points.csv "${scaled}")
  string(JSON problem SET "${problem}" observers "\"${out}/points.csv\"")
  file(WRITE ${out}/problem.json "${problem}")
  execute_process(COMMAND ${ROUTE} ${out}/problem.json -o ${out} -- -d databases/B407_fixed_load_factor.nod
      -v databases/B407.json --no-spectral -L warn RESULT_VARIABLE status OUTPUT_QUIET ERROR_VARIABLE err)
  if(NOT status EQUAL 0)
    message(FATAL_ERROR "niceops_route failed (${status}): ${err}")
  endif()
  file(READ ${out}/report.json report)
  string(JSON scored${scale} GET "${report}" candidates scored)
endforeach()
string(JSON objective GET "${report}" finalists 0 objective)
if(NOT objective GREATER 1000000)
  message(FATAL_ERROR "the best route has ${objective} people over the threshold, too few to test this")
endif()
if(NOT scored EQUAL scored00000)
  message(FATAL_ERROR "${scored} candidates scored, but ${scored00000} with the weights scaled")
endif()
execute_process(COMMAND ${CMAKE_COMMAND} -E compare_files ${OUT}/scale/route_1.csv ${OUT}/scale00000/route_1.csv
  RESULT_VARIABLE differ)
if(differ)
  message(FATAL_ERROR "the weights' scale changed the route found")
endif()
