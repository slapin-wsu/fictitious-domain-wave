#!/bin/bash
# Compile wave_web.cpp to WebAssembly for the browser simulator.
#   ./build.sh            -> site/wave.js + site/wave.wasm
# Needs Emscripten (installed in ~/emsdk, version 3.1.74).
set -e
cd "$(dirname "$0")"
source ~/emsdk/emsdk_env.sh > /dev/null 2>&1
mkdir -p site   # then copy site/wave.js and site/wave.wasm next to index.html
em++ -O2 -w wave_web.cpp -o site/wave.js \
  -sMODULARIZE=1 -sEXPORT_NAME=createWaveModule \
  -sENVIRONMENT=worker,node \
  -sINVOKE_RUN=0 -sEXIT_RUNTIME=1 \
  -sEXPORTED_RUNTIME_METHODS=FS,callMain \
  -sFORCE_FILESYSTEM=1 \
  -sALLOW_MEMORY_GROWTH=1 -sINITIAL_MEMORY=64MB -sMAXIMUM_MEMORY=2GB \
  -sSTACK_SIZE=32MB
ls -la site/wave.js site/wave.wasm
