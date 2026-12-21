"""Only scalar comparisons of masked endpoints enter the decoder."""
from itertools import chain
from collections import defaultdict, deque
from functools import lru_cache
from itertools import combinations, product
from math import ceil, log2
from pathlib import Path
from random import Random
import sys

import gates


class Algebra:
    """Exact finite tables. Pair readings are twice the quaternion inner product."""
    def __init__(self):
        self.words = sorted(gates.orbit(gates.letters()))
        ix = {w:i for i,w in enumerate(self.words)}
        self.unit = ix[gates.one]
        self.letters = tuple(sorted(ix[w] for w in gates.letters()))
        self.inv = [ix[gates.inv(w)] for w in self.words]
        self.mul = [[ix[gates.mul(x,y)] for y in self.words] for x in self.words]
        self.dot = [[self.words[row[j]][:2] for j in self.inv] for row in self.mul]
        self.reference = {self.dot[x][y]:(x,y) for x,y in product(self.letters,repeat=2)
                          if self.mul[x][y] != self.mul[y][x]}

    def axis(self,x):
        return min(x,self.inv[x])

    def fold(self,seq):
        a = self.unit
        for x in seq:
            a = self.mul[a][x]
        return a

    def original(self,order,d):
        p = self.unit
        for i in order:
            x = self.fold((self.inv[p],self.inv[d[i]],p))
            yield x
            p = self.mul[p][x]


A = Algebra()


@lru_cache(None)
def frame(x,y):
    refs = (A.unit,x,y,A.mul[x][y])
    table = {tuple(A.dot[z][r] for r in refs):z for z in range(120)}
    assert len(table)==120
    return table


class Insert:
    """Specify a shared subset once, then add a single handle per replay."""
    def __init__(self,base,i):
        self.base,self.i = base,i

    def __iter__(self):
        return chain(self.base,(self.i,))


class Meter:
    """Independent physical replay for small tests. Handles are 0..n-1."""
    def __init__(self,events):
        self.events = events
        self.count = 0

    def endpoint(self,mask):
        omit = set(mask)
        return A.fold(x for i,x in self.events if i not in omit)

    def read(self,mask,ref):
        self.count += 1
        return A.dot[self.endpoint(mask)][self.endpoint(ref)]


class FastMeter(Meter):
    """Simulator only. Cache relative products of reused subsets and one insert."""
    def __init__(self,events):
        super().__init__(events)
        self.pos,self.d = {},{}
        p = A.unit
        for k,(i,x) in enumerate(events):
            self.pos[i] = k
            self.d[i] = A.fold((p,A.inv[x],A.inv[p]))
            p = A.mul[p][x]
        self.p = p
        self.cache = {}

    def endpoint(self,mask):
        if not isinstance(mask,Insert):
            return A.mul[A.fold(self.d[i] for i in sorted(mask,key=self.pos.get))][self.p]
        from bisect import bisect_left
        # A mask is a shared immutable tuple with a single event appended.
        i,base = mask.i,mask.base
        if id(base) not in self.cache:
            s = sorted(base,key=self.pos.get)
            times = [self.pos[j] for j in s]
            pre = [A.unit]
            for j in s:
                pre.append(A.mul[pre[-1]][self.d[j]])
            if len(self.cache) >= 2:
                self.cache.clear()
            self.cache[id(base)] = (base,times,pre)
        _,times,pre = self.cache[id(base)]
        left = pre[bisect_left(times,self.pos[i])]
        return A.fold((left,self.d[i],A.inv[left],pre[-1],self.p))


def calibrate(n,read):
    """One choice of time arrow, fixed by placing handle 0 before its partner."""
    if not n:
        return {},None
    partner = next((j for j in range(1,n) if read((0,),(j,)) in A.reference),None)
    if partner is None:
        x = A.letters[0]
        return {j:x if read((0,),(j,))==A.dot[x][x] else A.inv[x]
                for j in range(n)},None
    x,y = A.reference[read((0,),(partner,))]
    lookup = frame(x,y)
    refs = ((),(0,),(partner,),(0,partner))

    def relative(mask):
        return lookup[tuple(read(mask,r) for r in refs)]
    return {j:relative((j,)) for j in range(n)},relative


def projected(left,right,d,query,rng,rounds):
    """Return ordered monochrome runs for two noncommuting axes."""
    runs = []
    stack = [(left,right)]
    while stack:
        l,r = stack.pop()
        if not l or not r:
            if l or r:
                runs.append(l or r)
            continue
        a,b = (l,r) if rng.randrange(len(l)+len(r)) < len(l) else (r,l)
        pivot = rng.choice(a)
        before,after = [],[]
        for j in b:
            first = query((pivot,j)) == A.mul[d[pivot]][d[j]]
            (after if first else before).append(j)
        lo,hi = [],[]
        pending = [i for i in a if i!=pivot]
        # Find events separated from the pivot by at least one b.
        for t in range(rounds):
            if not pending:
                break
            done = True
            for pool,out,early in ((before,lo,True),(after,hi,False)):
                if not pending or not pool:
                    continue
                if len(pool) <= 3 or (len(pool) <= rounds//2 and t >= rounds//2):
                    k = t if len(pool) <= 3 else t-rounds//2
                    if k >= len(pool):
                        continue
                    mask = (pool[k],)
                else:
                    mask = tuple(j for j in pool if rng.getrandbits(1))
                done = False
                if not mask:
                    continue
                prod = A.fold(d[j] for j in mask)
                keep = []
                for i in pending:
                    expected = A.mul[prod][d[i]] if early else A.mul[d[i]][prod]
                    (keep if query(Insert(mask,i))==expected else out).append(i)
                pending = keep
            if done:
                break
        stack.extend([(hi,after),([pivot]+pending,[]),(lo,before)])
    return runs


def recover(n,read,seed=0,bits=32,exact=False):
    """Return a compatible handle order, its original letters and free blocks."""
    d,query = calibrate(n,read)
    groups = defaultdict(list)
    for i,x in d.items():
        groups[A.axis(x)].append(i)
    rng = Random(seed)
    rounds = max(3,bits + ceil(log2(10*max(1,n)**2)))
    edges = [[] for _ in range(n)]
    deg = [0]*n

    def edge(i,j):
        edges[i].append(j)
        deg[j] += 1

    for a,b in combinations(groups.values(),2):
        if exact:
            for i,j in product(a,b):
                if query((i,j))==A.mul[d[i]][d[j]]:
                    edge(i,j)
                else:
                    edge(j,i)
            continue
        last = None
        for run in projected(a,b,d,query,rng,rounds):
            end = len(deg)
            deg.append(0)
            edges.append([])
            for i in run:
                if last is not None:
                    edge(last,i)
                edge(i,end)
            last = end
    ready = deque(i for i,x in enumerate(deg) if not x)
    order = []
    while ready:
        i = ready.popleft()
        if i<n:
            order.append(i)
        for j in edges[i]:
            deg[j] -= 1
            if deg[j]==0:
                ready.append(j)
    if len(order)!=n:
        raise ValueError("inconsistent precedence constraints")
    blocks = []
    for i in order:
        if not blocks or A.axis(d[blocks[-1][0]])!=A.axis(d[i]):
            blocks.append([])
        blocks[-1].append(i)
    return order,list(A.original(order,d)),blocks
