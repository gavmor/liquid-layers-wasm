cmake_minimum_required(VERSION 3.21)
project(pvfs2d)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(PVFS_SOURCES
  src/pvfs.cpp
  src/pvfs_chemistry.cpp
  src/pvfs_collision.cpp
  src/pvfs_interaction.cpp
  src/pvfs_query.cpp
  src/pvfs_ops.cpp
  src/pvfs_springs.cpp
)

# Shared compile and link settings. Fast-math is kept for speed, but finite-math-only is
# disabled so the NaN/inf cleanup in ParticleData::removeNonFinite cannot be optimized away.
set(PVFS_COMPILE_OPTIONS -msimd128 -mbulk-memory -ffast-math -fno-finite-math-only)
set(PVFS_LINK_OPTIONS
  -sALLOW_MEMORY_GROWTH=1
  -sENVIRONMENT=web,worker
  -sEXPORTED_RUNTIME_METHODS=HEAPF32,HEAPU8,HEAPU16,HEAP32
  $<$<CONFIG:Debug>:-sASSERTIONS=1>
  $<$<CONFIG:Release>:-O3>
  $<$<CONFIG:RelWithDebInfo>:-O2>
)

# Classic global-Module glue: drop-in for grantkotsite/ll and the websim project
# (loaded with a plain <script src="pvfs2d_v2_8.js">).
add_executable(pvfs2d_v2_8 ${PVFS_SOURCES})
set_target_properties(pvfs2d_v2_8 PROPERTIES SUFFIX ".js")
target_compile_options(pvfs2d_v2_8 PRIVATE ${PVFS_COMPILE_OPTIONS})
target_link_options(pvfs2d_v2_8 PRIVATE ${PVFS_LINK_OPTIONS})

# ES module build for bundled consumers (import pvfs from './pvfs2d.js') and for
# test/smoke.test.mjs under Node.
add_executable(pvfs2d ${PVFS_SOURCES})
set_target_properties(pvfs2d PROPERTIES SUFFIX ".js")
target_compile_options(pvfs2d PRIVATE ${PVFS_COMPILE_OPTIONS})
target_link_options(pvfs2d PRIVATE ${PVFS_LINK_OPTIONS}
  -sENVIRONMENT=web,worker,node -sEXPORT_ES6=1 -sMODULARIZE=1 -sEXPORT_NAME=pvfs --emit-tsd pvfs2d.d.ts)

# Single-file ES module build (WASM inlined) for Node/universal consumers.
add_executable(pvfs2d_single ${PVFS_SOURCES})
set_target_properties(pvfs2d_single PROPERTIES SUFFIX ".js")
target_compile_options(pvfs2d_single PRIVATE ${PVFS_COMPILE_OPTIONS})
target_link_options(pvfs2d_single PRIVATE ${PVFS_LINK_OPTIONS}
  -sENVIRONMENT=web,worker,node -sEXPORT_ES6=1 -sMODULARIZE=1 -sEXPORT_NAME=pvfs -sSINGLE_FILE=1 --emit-tsd pvfs2d_single.d.ts)

# Browser/worker-only single-file ES module build (no node:module imports, clean for Vite/bundlers).
add_executable(pvfs2d_browser ${PVFS_SOURCES})
set_target_properties(pvfs2d_browser PROPERTIES SUFFIX ".js")
target_compile_options(pvfs2d_browser PRIVATE ${PVFS_COMPILE_OPTIONS})
target_link_options(pvfs2d_browser PRIVATE ${PVFS_LINK_OPTIONS}
  -sENVIRONMENT=web,worker -sEXPORT_ES6=1 -sMODULARIZE=1 -sEXPORT_NAME=pvfs -sSINGLE_FILE=1)

set(WEB_FILES
  index.html
  corrosion.html
  canvas.html
  dat.gui.min.js
  lil-gui.esm.min.js
  ll.webmanifest
  favicon.ico
  icon192.png
  icon512.png
)

foreach(WEB_FILE ${WEB_FILES})
  foreach(CONFIG Debug Release RelWithDebInfo)
    configure_file(web/${WEB_FILE} ${CMAKE_CURRENT_BINARY_DIR}/${CONFIG}/${WEB_FILE} COPYONLY)
  endforeach()
endforeach()
