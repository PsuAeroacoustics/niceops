# Every option of niceops that names a file is an input or an output here, and no
# output may replace an input: the writers truncate, so a run that got as far as
# writing would have destroyed what it read.  An option that takes free text and
# is in none of the lists fails, so a new one is classified when it is added.
# cmake -DNICEOPS=<program> -DOUT=<folder> -P tests/check_file_options.cmake, from
# the source root.
cmake_minimum_required(VERSION 3.19)

set(inputs trajectoryfile operations database vehicle observer atmosphere rotor_history attitude ground_classes
  plate_table propagation_table urban_table buildings roofs facade_scattering_spectrum facade_relief terrain)
set(outputs output state dnlfile lden_file cnel_file lday_file levening_file lnight_file laeq_file lamax_file
  nax_file ta_file csel_file provenance_file provenance_spheres coverage_file powerfile epnl_file band_frames
  metricfile contour_file raster_file figfile statefigfile screen_database write_atmosphere export_sphere
  export_aam)
# The log, the manifest and the history options, which take a prefix, have checks
# of their own below, and the rest are not files.
set(others logfile manifest history band_history wind rotor_azimuth sync_group plate_mic_azimuth config)

execute_process(COMMAND "${NICEOPS}" --help OUTPUT_VARIABLE help)
string(REGEX MATCHALL "--[A-Za-z_]+ TEXT[ \n]" free_text "${help}")
list(LENGTH free_text count)
if(count LESS 40)
  message(FATAL_ERROR "found only ${count} text options in --help")
endif()
foreach(option IN LISTS free_text)
  string(REGEX REPLACE "^--([A-Za-z_]+) .*" "\\1" name "${option}")
  if(NOT name IN_LIST inputs AND NOT name IN_LIST outputs AND NOT name IN_LIST others)
    message(FATAL_ERROR "--${name} takes text and is neither an input nor an output in this test: add it, "
      "and to files_read() or the outputs in src/niceops.cpp if it names a file")
  endif()
endforeach()

file(MAKE_DIRECTORY "${OUT}")
set(victim "${OUT}/victim")
set(log "${OUT}/log")
macro(expect_refusal pattern)
  file(WRITE "${victim}" "precious\n")
  execute_process(COMMAND "${NICEOPS}" -l "${log}" ${ARGN} RESULT_VARIABLE status ERROR_VARIABLE summary
    OUTPUT_QUIET)
  if(status EQUAL 0 OR NOT summary MATCHES "${pattern}")
    message(FATAL_ERROR "expected a refusal matching '${pattern}' of ${ARGN}, got ${status}: ${summary}")
  endif()
  file(READ "${victim}" left)
  if(NOT left STREQUAL "precious\n")
    message(FATAL_ERROR "the refused run ${ARGN} wrote over its input")
  endif()
endmacro()
foreach(input IN LISTS inputs)
  # The log, which is appended to before anything is read, is held to the whole list.
  set(log "${victim}")
  expect_refusal("-l would overwrite the [a-z_]+ it reads" --${input} "${victim}")
  set(log "${OUT}/log")
endforeach()
# So is the manifest, which even a refused run writes.
foreach(input buildings facade_relief rotor_history attitude)
  expect_refusal("--manifest would overwrite the ${input} " --${input} "${victim}" --manifest "${victim}")
endforeach()
set(also_provenance_spheres --provenance_file "${OUT}/provenance.csv")
set(also_export_sphere --sphere_condition 0.1 0 0.006)
set(also_export_aam ${also_export_sphere})
foreach(output IN LISTS outputs)
  expect_refusal("would overwrite the vehicle it reads" -v "${victim}" --${output} "${victim}" ${also_${output}})
endforeach()
# Several tracks name their files after themselves; the same check meets the names they end with.
file(WRITE "${OUT}/197405AC_state.csv" "precious\n")
expect_refusal("-S would overwrite the vehicle it reads" -v "${OUT}/197405AC_state.csv" -S "${OUT}/s.csv"
  -t tracks/S-76D/197405AC.csv -t tracks/S-76D/197421AC.csv -o "${OUT}/a.csv")
# So do the histories, one to an observer: the track below is the second's.
foreach(option -i --band_history)
  file(COPY_FILE tracks/S-76D/197405AC.csv "${OUT}/history_i1.csv")
  file(SHA256 "${OUT}/history_i1.csv" before)
  expect_refusal("${option} would overwrite the trajectory it reads" -t "${OUT}/history_i1.csv" ${option}
    "${OUT}/history" -o "${OUT}/a.csv" --gridstep 1500)
  file(SHA256 "${OUT}/history_i1.csv" after)
  if(NOT after STREQUAL before)
    message(FATAL_ERROR "${option} wrote over the track it read")
  endif()
endforeach()
expect_refusal("--band_history output .* would overwrite another output" -i "${OUT}/both" --band_history "${OUT}/both"
  -o "${OUT}/a.csv")
expect_refusal("-i output .* would overwrite another output" -i "${OUT}/h" -o "${OUT}/h_i2.csv")
# Two outputs, one file; and the manifest, written on the way out, must not replace what is there.
expect_refusal("--lden_file output .* would overwrite another output" -D "${victim}" --lden_file "${victim}")
expect_refusal("-o output .* would overwrite another output" -o "${victim}" --manifest "${victim}")
expect_refusal("-D output .* would overwrite another output" -o "${OUT}/a.csv" --latlon --origin 40 -77
  -D "${OUT}/a_latlon.csv")
