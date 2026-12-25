#!/bin/bash
# Compiles every C++ program in the given folders, e.g.  ./build.sh ratio_scan loop_orbit
# With no arguments it does all of them. Each program is put next to its source file.
# horseshoe/ and never_flips/ use interval arithmetic and are skipped unless CAPD is installed.
cd "$(dirname "$0")" || exit 1
root=$PWD
[ $# -gt 0 ] || set -- $(find . -name '*.cpp' -printf '%h\n' | sort -u)
for folder in "$@"; do
    for source in "$folder"/*.cpp; do
        [ -e "$source" ] || continue
        flags="-O3 -march=native -fopenmp"
        if grep -q 'capd/' "$source"; then
            command -v capd-config >/dev/null || { echo "skipped (needs CAPD): $source"; continue; }
            # no fast or native options here: they could change the directed rounding
            flags="-O2 $(capd-config --cflags) "
            libs=$(capd-config --libs)
        else
            libs=
        fi
        g++ -std=c++20 -w $flags -I"$root/common" -o "${source%.cpp}" "$source" $libs &&
            echo "built ${source%.cpp}" || echo "FAILED $source"
    done
done
