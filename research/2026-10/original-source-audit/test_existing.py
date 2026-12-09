"""Compare the unmodified repository C++ program against a CF reference."""
from math import isqrt
from pathlib import Path
import json
import re
import subprocess
import time

ROOT = Path(__file__).resolve().parent

def pell_cf(D: int) -> tuple[int, int]:
    a0 = isqrt(D)
    if D <= 0 or a0*a0 == D:
        raise ValueError('D must be positive and nonsquare')
    m, den, a = 0, 1, a0
    pm2, pm1, qm2, qm1 = 0, 1, 1, 0
    while True:
        p, q = a*pm1+pm2, a*qm1+qm2
        if p*p-D*q*q == 1:
            return p, q
        pm2, pm1, qm2, qm1 = pm1, p, qm1, q
        m = den*a-m
        den = (D-m*m)//den
        a = (a0+m)//den

if __name__ == '__main__':
    start = time.perf_counter()
    failures = []
    n = 0
    for D in range(2, 1501):
        if isqrt(D)**2 == D:
            continue
        n += 1
        try:
            run = subprocess.run([str(ROOT/'conway_strassen_free'), str(D)],
                                 capture_output=True, text=True, timeout=1,
                                 check=True)
            x = int(re.search(r'^x = (\d+)$', run.stdout, re.M)[1])
            y = int(re.search(r'^y = (\d+)$', run.stdout, re.M)[1])
            expected = pell_cf(D)
            if (x, y) != expected:
                failures.append({'D': D, 'actual': [x,y], 'expected': expected})
        except Exception as e:
            failures.append({'D': D, 'error': repr(e)})
    result = {'program': 'continued/conway_strassen_free.cpp',
              'git_blob_sha': '5f90ce2cbb3ce5338946f6a1bc338c35a1aaa9fa',
              'range': [2,1500], 'nonsquare_inputs': n,
              'oracle': 'first norm-one ordinary continued-fraction convergent',
              'failures': failures,
              'elapsed_seconds_including_process_startup': time.perf_counter()-start}
    (ROOT/'test_results.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))
