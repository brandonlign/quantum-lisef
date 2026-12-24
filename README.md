# Optimal Distances of Binary Stabilizer Codes via Symplectic Extensions

Brandon Li, LISEF 2027

[LISEF research paper (PDF)](Li_Brandon_ResearchPaper.pdf)

Maximum distance for a binary stabilizer code with n physical qubits and k logical qubits.

| n | k | Distance | Result |
|---|---|---|---|
| 16 | 5 | 4 | [Exclusion of distance 5](verification/release16/check16.py) |
| 17 | 5 | 5 | [Generators for the new code](codes/17-5-5/verification/generators.txt) |
| 17 | 3 | 5 | [Crossing checks for distance 6](verification/check_crossing.py) |
| 18 | 3 | 6 | [Generators for the new code](codes/18-3-6/verification/frozen_A/generators.txt) |

## Check the results

Run these commands from the repository root with Python 3.12 and assertions enabled. The first two scripts check the generator lists from the paper, the logical operators and the upper bounds.

```sh
python3 codes/17-5-5/verification/check_paper.py
python3 codes/18-3-6/verification/check_paper.py
python3 codes/17-5-5/verification/verify_short.py
python3 codes/18-3-6/verification/verify_all.py
```

`verify_all.py` checks all three [[18,3,6]] codes from the search. Code A, in `frozen_A`, is the one printed in the paper.

The next checks cover the 16-qubit computation, its positive control, the ten certificates, the known lower bounds and the finite cases in the 17-qubit proof.

```sh
python3 verification/release16/check16.py
python3 verification/release16/control16.py
python3 verification/replay_certificates.py
python3 verification/check_constructions.py
python3 verification/check_crossing.py
python3 verification/check_kernel_argument.py
```

The local classification of extensions of the 43 seven-qubit codes needs one additional package.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install pynauty==2.8.8.1
.venv/bin/python verification/check_local_classification.py
```

## Longer 16-qubit checks

`check16.py` is the proof. The paper also describes two longer routes to the same result, and `replay.sh` runs them.

```sh
.venv/bin/python -m pip install -r verification/requirements.txt
export PYTHON="$PWD/.venv/bin/python"
bash verification/release16/replay.sh --second   # label search over 3,914 classes, 3 minutes
bash verification/release16/replay.sh --search   # direct search for the extension map, 45 core-hours
```

Logs from the full runs are in `verification/release16/search/logs`. [REPRODUCING.md](REPRODUCING.md) lists the setup, run time and expected output for every check.

## Full 17-qubit search

[verification/search17](verification/search17/README.md) has the programs that ran the search, and the saved node and leaf counts for every task. Any shortened-code class can be rerun and compared with those counts. The full-plane case (R = ⟨Z⁸, X⁸⟩) reruns in about 13 minutes on 8 cores.

```sh
cd verification/search17
../../.venv/bin/python classify.py                       # the 7-, 8- and 9-qubit classifications, 2 minutes
python3 controls.py                                      # known [[5,1,3]], [[16,4,5]] and [[16,1,6]] codes
../../.venv/bin/python search17.py rank-two              # the full-plane case, 13 minutes on 8 cores
../../.venv/bin/python search17.py rank-one --classes 0  # one rank-one class
```

The rank-one search took about 330 core-hours on an 8-core Apple M3 Mac, so `rank-one` runs the classes you choose. The 2,419,796 residual records it left take up about 7 GB and are stored separately.

## How the new codes were found

- [codes/18-3-6/search](codes/18-3-6/search) has the randomized gluing search that found code A, and the transvection scan that turned A into codes B and C. `python3 codes/18-3-6/search/replay.py` reruns both with the saved inputs and seed, and checks that they give the same codes and the same search logs (a few seconds, needs a C++ compiler).
- `codes/18-3-6/verification/frozen_*/check_errors.cpp` checks each code's distance in C++ by testing every error of weight 1 to 5.
- [codes/18-3-6/published-example-audit](codes/18-3-6/published-example-audit/audit_cel_published.py) shows that the matrix printed in the 1999 Cohen–Encheva–Litsyn example has no 9-dimensional self-dual subcode, which their construction needs.
- `codes/17-5-5/verification` also has the full weight-enumerator check (`verify.py`), a construction from one weight-eight word and an A5 symmetry (`construct_a5_orbit.py`), a logical basis (`build_logical_basis.py`), a test that the code is not equivalent to a GF(4)-linear code (`verify_local_unitary.py`) and a normal form (`normal_form/`).
