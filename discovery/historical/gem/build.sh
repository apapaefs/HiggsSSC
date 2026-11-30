#!/usr/bin/env bash
# Compile in a caller-selected scratch directory. Reuse the pinned archive hashes.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../../.." && pwd)
mkdir -p "${1:?usage: build.sh BUILD_DIRECTORY}"
cd "$1"
for file in pythia56.f jetset73.f; do
    if [[ ! -f "$file" ]]; then
        curl -fLsS "https://pythia.org/download/jetset/$file" -o "$file"
    fi
done
python3 - "$repo" <<'PY'
import hashlib, pathlib, sys
sys.path.insert(0, str(pathlib.Path(sys.argv[1]) / "discovery/mass_scan/gem_range/lepton_tag/background_mc/zee_audit"))
from vintage_runs import SOURCES
for name, expected in SOURCES.items():
    if hashlib.sha256(pathlib.Path(name).read_bytes()).hexdigest() != expected:
        raise ValueError(f"Unexpected source hash for {name}")
PY
fc=${FC:-gfortran}
cxx=${CXX:-c++}
for lib in pythia56 jetset73; do
    "$fc" -O2 -std=legacy -fallow-argument-mismatch -fno-automatic -c "$lib.f" -o "$lib.o"
done
"$fc" -O2 -c "$here/higgs.f90" -o higgs.o
"$cxx" -O2 -std=c++17 -I"$repo" $(root-config --cflags) -c "$here/response.cc" -o response.o
"$cxx" higgs.o response.o pythia56.o jetset73.o $(root-config --libs) \
    -L"$(dirname "$("$fc" -print-file-name=libgfortran.a)")" -lgfortran -o gem-signal
"$fc" -O2 -c "$here/continuum.f90" -o continuum.o
"$cxx" continuum.o response.o pythia56.o jetset73.o $(root-config --libs) \
    -L"$(dirname "$("$fc" -print-file-name=libgfortran.a)")" -lgfortran -o gem-continuum
