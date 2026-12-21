"""Exact quaternions (a+b phi)/2 in scalar,i,j,k order. No rounded group tests."""
from itertools import product
from collections import Counter
from math import gcd

one=(2,0,0,0,0,0,0,0)


def mul(x,y):
    out=[0]*8
    for i,j in product(range(4),repeat=2):
        a,b=x[2*i:2*i+2]
        c,d=y[2*j:2*j+2]
        sign=1 if not i*j or (j-i)%3==1 else -1
        k=2*(i^j)
        out[k]+=sign*(a*c+b*d)
        out[k+1]+=sign*(a*d+b*c+b*d)
    assert all(v%2==0 for v in out)
    return tuple(v//2 for v in out)


def inv(x):
    return x[:2]+tuple(-v for v in x[2:])


def bar(x):
    return tuple(v for a,b in zip(x[::2],x[1::2]) for v in (a+b,-b))


def letters():
    for u,v in product([-1,1],repeat=2):
        t=(0,0,u,0,-v,v)
        for j in (0,2,4):
            yield (0,1)+t[j:]+t[:j]


def reduce5(x):
    a,b,c,d=[3*(s+3*t)%5 for s,t in zip(x[::2],x[1::2])]
    return ((a+2*b)%5,(c+2*d)%5,(-c+2*d)%5,(a-2*b)%5)


def bracket(x,y):
    return mul(mul(x,y),inv(mul(y,x)))


def close(seed,op):
    s=set(seed)
    sizes=[len(s)]
    while True:
        t=s|{op(x,y) for x,y in product(s,repeat=2)}-{one}
        if t==s:
            return t,tuple(sizes)
        assert len(t)<=120
        sizes.append(len(t))
        s=t


def orbit(letters):
    letters=tuple(letters)
    s={one}
    while True:
        t=s|{mul(x,y) for x in s for y in letters}
        if t==s:
            return t
        assert len(t)<=120
        s=t


def signed(n):
    return {((-1+u*v)%n,-u*u%n,v*v%n,(-1-u*v)%n)
            for u,v in product(range(n),repeat=2) if gcd(u,v,n)==1}


if __name__=='__main__':
    L=set(letters())
    print(Counter(bracket(x,y)[:2] for x,y in product(L,repeat=2)))
    print(len(orbit(L)),len(set(map(reduce5,orbit(L)))),set(map(reduce5,L))==signed(5))
    print(Counter(close((x,y),bracket)[1] for x,y in product(L,repeat=2)))
