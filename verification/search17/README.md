# The [[17,3,6]] search

These are the programs that ran the search in Section 5 of the paper, with only
the options the search used. Each run is compared with the saved counts in
`data/`, so any class can be rerun and checked against the original records.

Setup, from the repository root:

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r verification/requirements.txt
cd verification/search17
```

`search17.py` compiles the two engines into `build/` on its first run (it needs
`cc` and `c++`).

## Commands

| Command | What it does | Time on 8 cores |
|---|---|---|
| `../../.venv/bin/python classify.py` | checks the 7-, 8- and 9-qubit code classifications the search starts from, and the local kernel classes | 2 min |
| `python3 controls.py` | runs the criterion and the completion solver on known [[5,1,3]], [[16,4,5]] and [[16,1,6]] codes | 1 s |
| `../../.venv/bin/python search17.py rank-two` | searches the full plane R = ⟨Z⁸, X⁸⟩ for all 15 shortened codes with hull dimension 0, in all six A6/A7 profiles | 13 min |
| `../../.venv/bin/python search17.py plan` | lists every rank-one task (2,527,936) and compares the task counts with the saved records | 26 min |
| `../../.venv/bin/python search17.py rank-one --classes 0 5 16051` | searches every task of the chosen shortened codes and compares the node and leaf counts with the saved records | seconds to minutes per class |

Every command stops with an error if any branch completes to a code or any count
differs from the saved records.

The whole rank-one search took about 330 core-hours, so `rank-one` runs only the
classes you choose. Classes 0 to 32,864 are the dimension-five shortened codes in
`data/nine-qubit-dim5.json`. `data/expected-rank-one.csv` has one row per class
and kernel case.

## Files

| File | Contents |
|---|---|
| `cases.py` | the rank-one tasks: kernel cases, the plane tests, symmetry reduction, chunks of 64 first images |
| `rank_one.c` | the Z engine for all five rank-one cases |
| `solve_kernel.py`, `solve_signed.py` | the Y completion solvers (kernel cases; hull dimension 5) |
| `rank_two.py`, `full_plane.cpp`, `solve_plane.py` | the full-plane search, its Z engine and its Y solver |
| `model.py`, `frames.py`, `symmetry.py`, `kernels.py` | binary symplectic algebra, local frames, symmetry groups, local kernels |
| `classify.py`, `count_extensions.cpp` | the classification checks |
| `controls.py` | the positive controls |
| `data/` | the code classifications, the local kernels and the saved counts |

## Saved counts

| Case (q, t, h) | Classes with tasks | Tasks | Nodes | Leaves |
|---|---|---|---|---|
| (1, 0, 1) | 26,752 | 715,492 | 741,264,808,626 | 795,265 |
| (2, 2, 1) | 26,752 | 373,066 | 436,112,704,522 | 375,380 |
| (2, 0, 3) | 5,995 | 1,331,238 | 1,563,082,148,426 | 1,860,601 |
| (3, 2, 3) | 5,190 | 101,075 | 41,861,484,096 | 11,496 |
| (3, 0, 5) | 117 | 7,065 | 54,492,245,852 | 1,229 |

The first three rows add up to the 2,419,796 records in the paper. For the full
plane, `data/expected-rank-two.csv` has the 72,827 saved partitions; `rank-two`
also searches the A6/A7 profiles that had no saved records, 88,305 partitions in all.
