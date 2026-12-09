import subprocess,re,random,math,statistics,sys

def run(prog,n,*opts):
    p=subprocess.run(['./'+prog,str(n),*opts],capture_output=True,text=True)
    if p.returncode:raise AssertionError((n,prog,opts,p.stderr[:300]))
    if prog in ('full_fast','full_repaired'):
        r=re.search(r'\nx=(\d+) y=(\d+)\n',p.stdout)
    else:r=re.search(r' x=(\d+) y=(\d+) steps=',p.stdout)
    return r.group(1),r.group(2)

rng=random.Random(0xC0FFEE)
entries=list(range(2,5001))+rng.sample(range(5001,1000001),800)
# Extra squareful cases, to stress lifting and p-adic orders
entries += [100460221,100685341,101247589,1094461,1336141]
entries += [d*s*s for d in [2,3,5,6,7,11,13,17,19,29,61] for s in [2,3,4,5,8,9,10,16,27,32,49,64,81,125,256,729,1024]]
failed=[];verified=0
for D in entries:
    if math.isqrt(D)**2==D:continue
    try:
        ref=run('cf_fast',D)
        got=run('full_fast',D,'--expand')
        if ref!=got:failed.append((D,'powered',ref,got)); break
        if D<400:
            got_no_shortcut=run('full_fast',D,'--expand','--no-shortcut')
            if ref!=got_no_shortcut:
                failed.append((D,'no-shortcut',ref,got_no_shortcut))
                break
        if D<1500:
            got3=run('full_fast',D,'--expand','--force-gmp')
            if ref!=got3:failed.append((D,'force-gmp',ref,got3));break
        verified+=1
    except Exception as exc:
        failed.append((D,str(exc)));break
print('verified',verified,'failures',len(failed)); print('failure details',failed[:1]);
if failed:sys.exit(1)
