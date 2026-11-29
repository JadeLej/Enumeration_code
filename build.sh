#!/bin/bash
VCPKG_PATH="vcpkg/installed/x64-linux"
g++ -O2 -fopenmp -x c Enum_WM_results_VF2.c \
  -I"$VCPKG_PATH/include/igraph" \
  -L"$VCPKG_PATH/lib" \
  -ligraph -lm \
  -o enum || { echo "compile failed"; exit 1; }
echo "built ./enum"
