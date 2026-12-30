# What GitHub does not render, in the documentation: \operatorname inside math (\mathrm
# serves), and a line break left as the two characters \n in the text.
# cmake -P tests/check_docs.cmake, from the source root.
cmake_minimum_required(VERSION 3.19)

file(GLOB documents README.md CLAUDE.md docs/*.md docs/internals/*.md)
list(LENGTH documents count)
if(count LESS 5)
  message(FATAL_ERROR "found ${count} documents: run from the source root")
endif()
set(faults "")
foreach(document ${documents})
  file(READ ${document} text)
  if(text MATCHES "\\\\operatorname{")
    string(APPEND faults "${document}: \\operatorname\n")
  endif()
  # TeX's own commands in \n go first.
  string(REGEX REPLACE "\\\\(nabla|nu|neq|ne|notin|not|nolimits|nonumber|ni)" "" text "${text}")
  if(text MATCHES "[^\n]*[a-z.,;)]\\\\n[A-Za-z][^\n]*")
    string(APPEND faults "${document}: a literal \\n in: ${CMAKE_MATCH_0}\n")
  endif()
endforeach()
if(faults)
  message(FATAL_ERROR "${faults}")
endif()
message(STATUS "${count} documents")
