from recover import A, FastMeter, Meter, Insert, recover, frame
from itertools import combinations,product
from random import Random


def sample(n,seed):
    r = Random(seed)
    events = list(enumerate(r.choices(A.letters,k=n)))
    r.shuffle(events)
    return events


def check(events,result):
    order,w,blocks = result
    assert sorted(order)==list(range(len(events)))
    truth = FastMeter(events)
    got = FastMeter(list(zip(order,w)))
    # One simultaneous conjugation, optionally after a global reversal.
    pos = {i:k for k,i in enumerate(order)}
    reverse = next((pos[i]>pos[j] for (i,_),(j,_) in combinations(events,2)
                    if A.axis(truth.d[i])!=A.axis(truth.d[j])),False)
    expect = list(reversed(events)) if reverse else events
    runs = []
    for i,_ in expect:
        if not runs or A.axis(truth.d[runs[-1][0]])!=A.axis(truth.d[i]):
            runs.append([])
        runs[-1].append(i)
    assert list(map(set,blocks))==list(map(set,runs))
    assert any(all(A.fold((g,A.inv[x] if reverse else x,A.inv[g]))==got.d[i]
                   for i,x in truth.d.items()) for g in range(120))
    # Actual physical replays, including masks never used by the decoder.
    m1,m2 = Meter(events),Meter(list(zip(order,w)))
    r = Random(103)
    for _ in range(12):
        masks = [tuple(i for i in order if r.getrandbits(1)) for _ in range(2)]
        assert m1.read(*masks)==m2.read(*masks)


def test_anchor():
    for x,y in product(A.letters,repeat=2):
        if A.axis(x)!=A.axis(y):
            assert len(frame(x,y))==120


def test_small():
    for n in range(15):
        for s in range(5):
            events = sample(n,s)
            for exact in (True,False):
                check(events,recover(n,Meter(events).read,seed=s,exact=exact))


def test_bulk():
    for s in range(4):
        e = sample(230,s)
        m = FastMeter(e)
        check(e,recover(len(e),m.read,seed=s,bits=10))
        r = Random(s)
        for _ in range(40):
            sel = r.sample(range(len(e)),100)
            mask = Insert(tuple(sel[:-1]),sel[-1])
            assert m.endpoint(mask)==Meter(e).endpoint(mask)


def test_hidden_swap():
    x,y = next(iter(A.reference.values()))
    n = 210
    d = {i:x if i<n else y for i in range(2*n)}
    order = list(range(2*n))
    order[n-1],order[n] = order[n],order[n-1]
    e = list(zip(order,A.original(order,d)))
    check(e,recover(2*n,FastMeter(e).read))


def test_irrecoverable():
    x = A.letters[0]
    e = [(i,x if i%2 else A.inv[x]) for i in range(8)]
    check(e,recover(len(e),Meter(e).read))
    a,b = Meter(e),Meter(e[::-1])
    for flags in product([0,1],repeat=len(e)):
        s = [i for i,f in enumerate(flags) if f]
        assert a.endpoint(s)==b.endpoint(s)


def test_passive_loops():
    from collections import Counter
    x,y = next(iter(A.reference.values()))
    def prefixes(word):
        p = A.unit
        c = Counter([p])
        for a in word:
            p = A.mul[p][a]
            c[p] += 1
        return c,p
    seen = set()
    for bits in product((x,y),repeat=6):
        if bits.count(x)==3:
            word = [a for a in bits for _ in range(10)]
            c,p = prefixes(word)
            assert p==A.unit
            seen.add(tuple(sorted(c.items())))
    assert len(seen)==1


def test_pair_lower_bound():
    x,y = next(iter(A.reference.values()))
    base = list(range(8))
    d = {i:x if i<4 else y for i in base}
    def relative(order,mask):
        m = Meter(list(zip(order,A.original(order,d))))
        return A.mul[m.endpoint(mask)][A.inv[m.endpoint(())]]
    for i,j in product(range(4),range(4,8)):
        swapped = [k for k in base[:4] if k!=i]+[j,i]+[k for k in base[4:] if k!=j]
        changed = [s for s in combinations(base,2) if relative(base,s)!=relative(swapped,s)]
        assert changed==[(i,j)]


def test_anonymous():
    from anonymous import twins,census
    from collections import Counter
    from math import comb
    for positive in (False,True):
        for k in range(6):
            a,b = twins(k,positive)
            assert a!=b and census(a,k)==census(b,k)
            assert [sum(row.values()) for row in census(a,k)]==[comb(len(a),j) for j in range(k+1)]
    a,b = twins(2)
    for word in (a,b):
        m = Meter(list(enumerate(word)))
        for k,row in enumerate(census(word,3)):
            assert row==Counter(m.endpoint(s) for s in combinations(range(8),k))
