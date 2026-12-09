#!/usr/bin/env python3
"""Local benchmark: reported compute_us excludes printing, includes exact norm tests.
Dependencies: g++ with GMP, Python 3. Output is CSV.
"""
import csv,math,random,re,statistics,subprocess,sys
from pathlib import Path
N=int(sys.argv[1]) if len(sys.argv)>1 else 35
rng=random.Random(20261030)
records=[61,661,9949,1094461,100460221,100685341,101247589]
sets={"<10k":[],"10k-1m":[],"1m-100m":[]}
for label,(lo,hi) in zip(sets,[(2,10000),(10000,1000000),(1000000,100000000)]):
    while len(sets[label])<N:
        d=rng.randrange(lo,hi)
        if math.isqrt(d)**2!=d:sets[label].append(d)

def measure(exe,n,*opts):
    p=subprocess.run([str(exe),str(n),*opts],capture_output=True,text=True,check=True)
    return sum(map(int,re.findall(r'(?:compute_us|expand_us)=(\d+)',p.stderr))) if exe=='./full_fast' else int(re.search(r'compute_us=(\d+)',p.stderr).group(1))

output=[]
for label,ds in [('selected',records),*sets.items()]:
    for d in ds:
        fast=statistics.median(measure('./full_fast',d,'--expand') for _ in range(3))
        cfo=statistics.median(measure('./cf_fast',d) for _ in range(3))
        original_gmp=statistics.median(measure('./full_fast',d,'--expand','--force-gmp') for _ in range(3))
        row=dict(group=label,D=d,conway_fast_us=fast,conway_allgmp_us=original_gmp,cf_fast_us=cfo,speedup=round(cfo/fast,3))
        output.append(row)
    ratios=[r['speedup'] for r in output if r['group']==label]
    print('group',label,'n',len(ratios),'median cf/conway',statistics.median(ratios),'min',min(ratios),'max',max(ratios),flush=True)
with open('benchmark_full_output_results.csv','w',newline='') as out:
    w=csv.DictWriter(out,fieldnames=output[0].keys());w.writeheader();w.writerows(output)
