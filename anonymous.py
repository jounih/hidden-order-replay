"""Count unlabelled endpoints separately for each number of omissions."""
from collections import Counter
from recover import A


def twins(k,positive=False):
    x,y = next(iter(A.reference.values()))
    a,b = ((x,)*10,(y,)*10) if positive else ((x,A.inv[x]),(y,A.inv[y]))
    for _ in range(k):
        a,b = a+b,b+a
    return a,b


def census(word,k):
    rows = [Counter({A.unit:1})]+[Counter() for _ in range(k)]
    for x in word:
        for j in range(k,-1,-1):
            rows[j] = Counter({A.mul[g][x]:c for g,c in rows[j].items()})
            if j:
                rows[j].update(rows[j-1])
    return rows


if __name__=='__main__':
    for k in range(8):
        a,b = twins(k)
        ca,cb = census(a,k+1),census(b,k+1)
        print(k,len(a),ca[:-1]==cb[:-1],ca[-1]!=cb[-1])
