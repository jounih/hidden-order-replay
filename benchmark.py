"""Bounded CPU benchmark. Pair replays are counted as scalar dot queries."""
from time import perf_counter
from math import log2, factorial, comb
from collections import Counter
start = perf_counter()
from recover import A, FastMeter, Meter, recover
from test_recover import check, sample
print("setup seconds",perf_counter()-start)


def run(e,mode,seed=5,verify=True):
    t = perf_counter()
    m = (Meter if mode=='literal' else FastMeter)(e)
    result = recover(len(e),m.read,seed=seed,exact=mode=='pairs')
    elapsed = perf_counter()-t
    print(len(e),mode,m.count,len(result[2]),round(elapsed,4),flush=True)
    if mode=='pooled':
        order,letters,blocks = result
        letter = dict(zip(order,letters))
        invisible = sum(log2(comb(len(b),sum(letter[i]==letter[b[0]] for i in b))) for b in blocks)
        groups = Counter(A.axis(x) for x in m.d.values())
        different = (len(e)**2-sum(t*t for t in groups.values()))//2
        print("pair scalar reads excluding anchors",4*different,"hidden label and letter bits",
              sum(log2(factorial(len(b))) for b in blocks),invisible,flush=True)
    if verify:
        check(e,result)


if __name__=='__main__':
    for n in [64,512,2048,8192]:
        e = sample(n,43)
        if n==64:
            run(e,'literal')
        if n<=512:
            run(e,'pairs')
        run(e,'pooled')
