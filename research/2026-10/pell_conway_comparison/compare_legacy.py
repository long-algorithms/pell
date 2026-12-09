#!/usr/bin/env python3
"""Optional wall-clock comparison to the unmodified conway_strassen_free.cpp.
Warning: process startup and decimal printing ARE included in this comparison.
This is NOT the same as timing original conway_full.cpp.
"""
import statistics,subprocess,time,sys
cases=[61,661,9949,1094461,100460221]
for d in cases:
    medians={}
    for exe in ['legacy_free','full_fast','cf_fast']:
        samples=[]
        for _ in range(7):
            cmd=['./'+exe,str(d)] + (['--expand'] if exe=='full_fast' else [])
            t0=time.perf_counter_ns()
            r=subprocess.run(cmd,capture_output=True,text=True,check=True)
            samples.append((time.perf_counter_ns()-t0)/1000)
        medians[exe]=round(statistics.median(samples))
    print(d,medians,flush=True)
