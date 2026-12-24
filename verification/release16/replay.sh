#!/usr/bin/env bash
# Replay the computations in the proof that no [[16,5,5]] qubit stabilizer code exists.
#
#   ./replay.sh            the proof (about a minute, standard library only): check16.py
#                          (certificates, parity, length-eight lemma, the 7- and 8-qubit code
#                          lists, the label elimination and the anticommuting pairs) and the
#                          positive control control16.py
#   ./replay.sh --second   also the earlier route, kept as a second check: the certificate
#                          files in ../certificates, the parity congruence (needs sympy) and the label search
#                          over all 3,914 shortened-code classes (about three minutes)
#   ./replay.sh --census   also re-verify census/cells.json up to length ten (needs pynauty;
#                          CENSUS_PYTHON=... selects a different interpreter for this step)
#   ./replay.sh --search   also the direct search for the extension map (DFS and SAT over all
#                          classes with m <= 9, about 45 core-hours)
#   Environment: PYTHON, CENSUS_PYTHON, CC.
set -euo pipefail
cd "$(dirname "$0")"
PY=$(command -v "${PYTHON:-python3}" || echo "${PYTHON:-python3}"); case "$PY" in /*) ;; *) PY="$PWD/$PY";; esac
PYC=$(command -v "${CENSUS_PYTHON:-$PY}" || echo "${CENSUS_PYTHON:-$PY}"); case "$PYC" in /*) ;; *) PYC="$PWD/$PYC";; esac
CC=${CC:-cc}
SECOND=0; CENSUS=0; SEARCH=0
for a in "$@"; do case "$a" in --second) SECOND=1;; --census) CENSUS=1;; --search) SEARCH=1;; *) echo "unknown option $a"; exit 2;; esac; done

echo "== 1. The proof: check16.py (compare with EXPECTED_OUTPUT.txt)"
OUT=$($PY check16.py); echo "$OUT"
if [ "$OUT" != "$(cat EXPECTED_OUTPUT.txt)" ]; then echo "FAILED: output differs from EXPECTED_OUTPUT.txt"; exit 1; fi

echo "== 2. Positive control on a [[16,4,5]] code"
$PY control16.py

if [ $SECOND = 1 ]; then
  echo "== 3. Second check: certificate files, parity congruence, label search over 3,914 classes"
  $PY ../replay_certificates.py
  $PY parity_congruence.py | tail -1
  $PY labels/check_labels.py
fi

if [ $CENSUS = 1 ]; then
  echo "== 4. Census: completeness of cells.json and empty cells"
  $PYC census/check_cells.py | tail -6
fi

if [ $SEARCH = 1 ]; then
  # every search below must end with "survivors []"; a node-limit stop counts as a survivor
  check_none() {
    local out; out=$(cat); echo "$out"
    if ! echo "$out" | grep -q survivors || echo "$out" | grep survivors | grep -vq 'survivors \[\]$'; then
      echo "FAILED: unresolved classes"; exit 1; fi
  }
  # a positive control must report that a map exists
  check_found() {
    local out; out=$(cat); echo "$out"
    echo "$out" | grep -Eq ': (FOUND|True) ' || { echo "FAILED: positive control"; exit 1; }
  }
  echo "== 5. Direct search for the extension map"
  cd search
  for p in phisearch phisearch2 phisearch3; do $CC -O3 -o $p $p.c; done
  echo "-- positive controls on the [[16,4,5]] code (all must be FOUND/True)"
  for p in phisearch phisearch2 phisearch3; do PHIPROG=./$p $PY control_c.py | tail -1 | check_found; done
  $PY sat_control.py | tail -1 | check_found
  $PY sat_sym_control.py | tail -1 | check_found
  echo "-- m=6,7,8: DFS without symmetry reduction"
  PHIPROG=./phisearch2 $PY run_c.py 6 7 8 | grep survivors | check_none
  echo "-- m=6,7,8: SAT with symmetry breaking"
  $PY sat_sym.py 6:all 7:all 8:all | tail -1 | check_none
  echo "-- m=9: two separate depth-first searches"
  PHIPROG=./phisearch $PY run_c.py 9 | grep survivors | check_none
  $PY run_m9_alt.py all 7 | tail -1 | check_none
fi
echo "REPLAY OK"
