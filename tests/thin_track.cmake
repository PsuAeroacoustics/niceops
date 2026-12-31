# Copies a track without some of its states: past line FROM only every EVERY-th
# line is kept, and lines GAP_FROM to GAP_TO are left out.
# cmake -DIN=<track> -DOUT=<track> -DFROM=<n> -DEVERY=<n> -DGAP_FROM=<n>
# -DGAP_TO=<n> -P tests/thin_track.cmake
cmake_minimum_required(VERSION 3.19)

file(STRINGS "${IN}" lines)
set(text "")
set(number 0)
foreach(line IN LISTS lines)
  math(EXPR number "${number} + 1")
  math(EXPR phase "${number} % ${EVERY}")
  if((number GREATER FROM AND NOT phase EQUAL 0) OR (number GREATER_EQUAL GAP_FROM AND number LESS_EQUAL GAP_TO))
    continue()
  endif()
  string(APPEND text "${line}\n")
endforeach()
file(WRITE "${OUT}" "${text}")
