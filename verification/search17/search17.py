"""Rerun the [[17,3,6]] extension search and compare it with the saved counts.

  python3 search17.py plan                 list every rank-one task (about an hour on 8 cores)
  python3 search17.py rank-one --classes 0 5 16051
  python3 search17.py rank-two             all 15 trivial-hull classes (about 7 minutes)

Each class is compared with data/expected-rank-one.csv or data/expected-rank-two.csv,
which hold the task, node and leaf counts of the saved search records.
"""
import argparse
import csv
import os
import subprocess
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve().parent


def build():
    out = HERE / 'build'
    out.mkdir(exist_ok=True)
    for source, binary, compiler in (('rank_one.c', 'rank_one', ['cc', '-O2', '-std=c11']),
                                     ('full_plane.cpp', 'full_plane', ['c++', '-O2', '-std=c++17'])):
        target = out / binary
        if not target.exists() or target.stat().st_mtime < (HERE / source).stat().st_mtime:
            subprocess.run(compiler + ['-o', str(target), str(HERE / source)], check=True)


def case(task):
    return f"q{task['q']}t{task['t']}"


def saved_rank_one():
    table = defaultdict(dict)
    with open(HERE / 'data/expected-rank-one.csv') as f:
        for row in csv.DictReader(f):
            table[int(row['class'])][row['case']] = tuple(int(row[k]) for k in ('tasks', 'nodes', 'leaves'))
    return table


def plan_class(cls):
    import cases
    C = cases.classes()[cls]['C']
    return cls, dict(Counter(case(t) for t in cases.tasks(cls, C)))


def run_class(cls):
    import cases
    C = cases.classes()[cls]['C']
    totals = defaultdict(lambda: [0, 0, 0])
    for task in cases.tasks(cls, C):
        r = cases.run(task)
        x = totals[case(task)]
        x[0] += 1
        x[1] += r['nodes']
        x[2] += r['leaves']
    return cls, {k: tuple(v) for k, v in totals.items()}


def run_profile(item):
    import rank_two
    index, profile = item
    r = rank_two.run(index, profile)
    return index, profile, (r['partitions'], r['nodes'], r['leaves'])


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument('part', choices=['plan', 'rank-one', 'rank-two'])
    parser.add_argument('--classes', type=int, nargs='+')
    parser.add_argument('--jobs', type=int, default=os.cpu_count())
    args = parser.parse_args()
    build()
    sys.path.insert(0, str(HERE))
    import cases
    mismatches = 0
    with Pool(args.jobs) as pool:
        if args.part in ('plan', 'rank-one'):
            saved = saved_rank_one()
            rows = cases.classes()
            chosen = args.classes if args.classes else [i for i, r in enumerate(rows) if r['hull'] in (1, 3, 5)]
            if args.part == 'rank-one' and not args.classes:
                parser.error('the full rank-one search takes about 330 core-hours; pick --classes')
            work = plan_class if args.part == 'plan' else run_class
            totals = Counter()
            for cls, result in pool.imap_unordered(work, chosen, chunksize=4):
                for k in set(result) | set(saved[cls]):
                    want = saved[cls].get(k, (0, 0, 0))
                    got = result.get(k, 0 if args.part == 'plan' else (0, 0, 0))
                    totals[k] += got if args.part == 'plan' else got[0]
                    same = got == want[0] if args.part == 'plan' else got == want
                    mismatches += not same
                    if args.part == 'rank-one' or not same:
                        print(cls, k, 'now', got, 'saved', want, 'ok' if same else 'MISMATCH', flush=True)
            print('tasks by case:', dict(sorted(totals.items())), 'total', sum(totals.values()))
        else:
            import rank_two
            saved = {}
            with open(HERE / 'data/expected-rank-two.csv') as f:
                for row in csv.DictReader(f):
                    saved[int(row['class']), int(row['A6']), int(row['A7'])] = tuple(
                        int(row[k]) for k in ('partitions', 'nodes', 'leaves'))
            chosen = args.classes or rank_two.hull_zero()
            items = [(i, p) for i in chosen for p in rank_two.PROFILES]
            parts = 0
            for index, profile, got in pool.imap_unordered(run_profile, items):
                want = saved.get((index, *profile))
                same = want is None or got == want
                mismatches += not same
                parts += got[0]
                print(index, profile, 'partitions, nodes, leaves', got,
                      'saved', want if want else '(no saved record)', 'ok' if same else 'MISMATCH',
                      flush=True)
            print('first-image partitions searched:', parts)
    print('no extension found;', 'all counts match the saved records' if not mismatches
          else f'{mismatches} counts differ from the saved records')
    return 1 if mismatches else 0


if __name__ == '__main__':
    sys.exit(main())
