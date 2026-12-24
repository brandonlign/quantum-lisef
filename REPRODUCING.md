# Reproducing the results

Run every command from the repository root with assertions enabled (never `python3 -O`). A check that passes exits with status 0, and a failed check raises an error.

Most checks use only the Python standard library. For the ones that need packages, use Python 3.12:

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r verification/requirements.txt
```

## The [[17,5,5]] code

| Command | What it checks | Expected output | Time |
|---|---|---|---|
| `python3 codes/17-5-5/verification/verify_short.py` | 12 independent commuting generators, 1,276 different syndromes for errors on up to two qubits, a weight-five logical operator | the stabilizer weight counts | 1 s |
| `python3 codes/17-5-5/verification/check_paper.py` | the generator table, the weight-five operator and the upper bound in the paper | `PASS` on each line | 1 s |
| `python3 codes/17-5-5/verification/verify.py` | rank, commutation, the full stabilizer and centralizer weight enumerators, and that the generators match `generators.txt` | the enumerators as JSON | 6 s |
| `python3 codes/17-5-5/verification/construct_a5_orbit.py` | rebuilds the code from one weight-eight word and an A5 symmetry | `"same_code": true` | 1 s |
| `python3 codes/17-5-5/verification/build_logical_basis.py` | five logical X/Z pairs, matching `logical_basis.json` | `PASS` | 1 s |
| `python3 codes/17-5-5/verification/verify_local_unitary.py` | a shortening that no GF(4)-linear code can have | `PASS` | 1 s |
| `python3 codes/17-5-5/verification/normal_form/verify_standalone.py` and `verify_equivalence.py` | the normal form and its equivalence with `generators.json` | the rows as JSON | 1 s |

## The [[18,3,6]] codes

| Command | What it checks | Expected output | Time |
|---|---|---|---|
| `python3 codes/18-3-6/verification/check_paper.py` | the generator table, 1,432 different syndromes for errors on up to two qubits, none shared with a three-qubit error, the weight-six operator and the upper bound in the paper | `PASS` on each line | 1 s |
| `python3 codes/18-3-6/verification/verify_all.py` | all 32,768 stabilizers and 2,097,152 normalizer elements of codes A, B and C, how A was built from its two sides, and how B and C come from A | `codes/18-3-6/verification/EXPECTED_VERIFICATION.txt` | 3 s |
| `python3 codes/18-3-6/search/replay.py` | reruns the gluing search that found code A and the transvection scans that give B and C, and compares them with the saved results (needs a C++ compiler) | the same codes and logs | 5 s |
| `c++ -O3 -std=c++17 -o ce codes/18-3-6/verification/frozen_A/check_errors.cpp && ./ce` (also `frozen_B`, `frozen_C`) | every error of weight 1 to 5 has a nonzero syndrome | `PASS` | 1 s |
| `python3 codes/18-3-6/published-example-audit/audit_cel_published.py` | the matrix printed in the 1999 Cohen–Encheva–Litsyn example has no 9-dimensional self-dual subcode | `"status": "PASS"` | 1 s |

## No [[16,5,5]] code

| Command | What it checks | Expected output | Time |
|---|---|---|---|
| `python3 verification/release16/check16.py` | the five certificates, the parity identity, the length-eight lemma, the lists of 43 seven-qubit and 1,579 eight-qubit codes, and the label elimination | `verification/release16/EXPECTED_OUTPUT.txt` | 20 s |
| `python3 verification/release16/control16.py` | the same elimination on a known [[16,4,5]] code | all 6 true labels survive | 1 min |

`bash verification/release16/replay.sh` runs both and ends with `REPLAY OK`. Its options add the longer routes. Put `PYTHON="$PWD/.venv/bin/python"` before the command to use the packages.

| Option | What it adds | Time |
|---|---|---|
| `--second` | the certificate files, the parity congruence and the label search over all 3,914 shortened-code classes | 3 min |
| `--census` | a recount of the shortened-code classes | minutes |
| `--search` | the direct search for the extension map with two encodings, m = 6 to 9 (needs a C compiler) | 45 core-hours |

Logs from the full runs are in `verification/release16/search/logs`.

## No [[17,3,6]] code

These checks take a few seconds.

| Command | What it checks |
|---|---|
| `python3 verification/replay_certificates.py` | all ten certificates, five for each length |
| `python3 verification/check_constructions.py` | the known codes that give the lower bounds |
| `python3 verification/check_crossing.py` | the weight identities, the 56 dimension-six classes and the crossing words |
| `python3 verification/check_kernel_argument.py` | the finite cases in the kernel argument |
| `.venv/bin/python verification/check_local_classification.py` | the classification of extensions of the 43 seven-qubit codes |

### The search

Run these from `verification/search17` with the packages installed. [Its README](verification/search17/README.md) describes the files.

| Command | What it does | Time |
|---|---|---|
| `../../.venv/bin/python classify.py` | the 7-, 8- and 9-qubit code classifications and the local kernels | 2 min |
| `python3 controls.py` | the criterion and the completion solver on known [[5,1,3]], [[16,4,5]] and [[16,1,6]] codes | 1 s |
| `../../.venv/bin/python search17.py rank-two` | the full-plane case for all 15 hull-0 classes, compared with the saved counts | 13 min on 8 cores |
| `../../.venv/bin/python search17.py plan` | every rank-one task (2,527,936), compared with the saved task counts | 26 min on 8 cores |
| `../../.venv/bin/python search17.py rank-one --classes 0 5 16051` | every task of the chosen classes, compared with the saved node and leaf counts | minutes |

The full rank-one search took about 330 core-hours on an 8-core Apple M3 Mac and left 2,419,796 residual records. The records take up about 7 GB and are stored separately.
