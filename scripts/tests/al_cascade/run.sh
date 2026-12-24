#!/usr/bin/env bash
# build and run the cascade test against the active Geant4 (geant4.sh sourced): run.sh <work dir>
set -e; S=$(cd "$(dirname "$0")/../../.." && pwd); mkdir -p "$1"; cd "$1"
g++ -O2 -std=c++17 $(geant4-config --cflags) -I$S/include -I$S/../MX17_Geant/shared $S/scripts/tests/al_cascade/test_al_cascade.cc $S/src/AlCaptureCascade.cc $S/src/PhysicsList.cc $(geant4-config --libs) -o test_al_cascade
for on in 0 1; do ./test_al_cascade $on 200000 2>&1 | grep -A3 "^cascade\|--al-cascade\|Exception"; done
