"""Rerun the two searches behind the [[18,3,6]] codes and compare with the saved results.

1. search.cpp glues an 8-qubit and a 10-qubit local code. With the saved inputs and
   seed it finds the quotient map of code A (verification/construction/HIT.json).
2. scan_transvections.cpp applies every weight-4 transvection to code A. The Z-type
   scan finds no distance-6 code with stabilizer minimum weight 7; the Pauli scan
   finds codes B and C.

Run: python3 codes/18-3-6/search/replay.py   (needs a C++17 compiler; a few seconds)
"""
import json
import shutil
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
CODE = HERE.parent / 'verification'


def build(source, folder):
    binary = folder / source.stem
    subprocess.run(['c++', '-O3', '-std=c++17', '-o', str(binary), str(HERE / source)], check=True)
    return binary


def main():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        run = tmp / 'run'
        shutil.copytree(HERE / 'input', run)
        out = subprocess.run([str(build(Path('search.cpp'), tmp)), str(run), '0', '1', '32', '100000', '0',
                              str(run / 'TARGET.tsv')], capture_output=True, text=True, check=True).stdout
        print(out.strip())
        for made, saved in (('HIT.json', CODE / 'construction/HIT.json'),
                            ('PHYSICAL_HIT_CONTEXT.json', CODE / 'construction/PHYSICAL_HIT_CONTEXT.json')):
            assert json.loads((run / made).read_text()) == json.loads(saved.read_text()), made
        for made, saved in (('ROOTS_0_1_f32_n100000_s0.txt', 'roots.txt'),
                            ('COVERAGE_0_1_f32_n100000_s0.tsv', 'coverage.tsv')):
            assert (run / made).read_bytes() == (HERE / 'expected' / saved).read_bytes(), made
        print('gluing search: same map as code A, same search log\n')

        rows = (HERE / 'input/code_A_rows.txt').read_text().split()
        assert rows[:15] == (CODE / 'RAW15.rows').read_text().split()[2:]
        scan = build(Path('scan_transvections.cpp'), tmp)
        for name, extra in (('z4', []), ('pauli4', ['pauli'])):
            log = subprocess.run([str(scan), str(HERE / 'input/code_A_rows.txt'), str(tmp / f'{name}.tsv')] + extra,
                                 capture_output=True, text=True, check=True).stdout
            print(log.strip())
            assert log == (HERE / 'expected' / f'{name}_scan.txt').read_text(), name
            assert (tmp / f'{name}.tsv').read_bytes() == (HERE / 'expected' / f'{name}_masks.tsv').read_bytes(), name
        for code, mask in (('B', 4328808577), ('C', 8607273026)):
            assert f'MATCH mask {mask} ' in log, code
        print('transvection scans: same output; the two matches give codes B and C')


if __name__ == '__main__':
    main()
