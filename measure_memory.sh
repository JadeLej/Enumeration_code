#!/bin/bash
VCPKG_PATH="vcpkg/installed/x64-linux"
export LD_LIBRARY_PATH="$VCPKG_PATH/lib:$LD_LIBRARY_PATH"
g++ -O2 -fopenmp -x c Enum_WM_results_VF2.c \
  -I"$VCPKG_PATH/include/igraph" \
  -L"$VCPKG_PATH/lib" \
  -ligraph -lm \
  -o enum_mem || { echo "compile failed"; exit 1; }
for cell in "8 4" "8 5" "8 6" "12 4" "12 5" "12 6"; do
  set -- $cell
  m=$1; z=$2
  printf "enum\n0\n100\n%d\n%d\n2\n%d\n" "$m" "$m" "$z" | ./enum_mem | grep "^MEMORY"
done
