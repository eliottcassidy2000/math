"""Actual two-apex switch at a common third coefficient, with fixed Nim sums."""
from itertools import product
from math import gcd
from chan_pak_two_apex_23_61 import TRANS, START, OUT, STATES, transfer
from chan_pak_quintic_gaps import K, covers
from chan_pak_six_carry_interval import nim

SEEDS = ["0010010", "1001000"]
V = "1001001"
A = ((-39,-138,504), (-75,-20,504))
L = ((260,-1337,2018), (102,-1042,2018))
R = (-39,73,0)
N = len(STATES)


def state(w):
    y = [int(i == START) for i in range(N)] * 2
    for j in w:
        y = step(y, j)
    return y


def step(y, j):
    ans = [0] * (2*N)
    for off, letter in [(0,j),(N,2*(j&1)+(j>>1))]:
        for weight, edges in zip(y[off:off+N], TRANS[letter]):
            for e in edges:
                ans[off+e] += weight
    return ans


def word(u, v):
    return [2*int(a)+int(b) for a,b in zip(u,v)]


def legal(n):
    return [w for w in product((0,1),repeat=n)
            if all(not(a*b) for a,b in zip(w,w[1:]))]


def support_witness():
    for n in range(1,8):
        hits = []
        for v in legal(n):
            if not v[0] or not v[-1]:
                continue
            val = int("".join(map(str,v)),2)
            e = 0
            while val % (3**(e+1)) == 0:
                e += 1
            m = n+e
            ext = v+(0,)*e
            weights = [sum(2**(abs(i-j)-1)*3**(m-1-max(i,j))*bit
                           for j,bit in enumerate(ext) if i!=j) for i in range(m)]
            seen = {}
            for u in legal(m):
                addr = word(u,ext)
                x = sum(a*b for a,b in zip(weights,u))
                assert 2*x == transfer(addr)[3]
                for start in range(1<<((m-1).bit_length())):
                    key = (x,start,nim([0]*start+addr))
                    if key in seen:
                        hits.append((val,start,x,seen[key],"".join(map(str,u))))
                    seen[key]="".join(map(str,u))
        if n<7:
            assert not hits
        else:
            assert len(hits)==10 and {r[0] for r in hits}=={73,81}
        print("collision count by span",n,len(hits))
        for h in hits:
            print(h)


def certify():
    for i, s in enumerate(SEEDS):
        core = word(s, V)
        assert transfer(core)[1:] == A[i]
        assert transfer([2,0]+core)[1:] == tuple(a+2*b+2*c for a,b,c in zip(A[i],L[i],R))
    for skip in (0,4,8,12,16):
        p, q = (nim([0]*skip+word(s,V)) for s in SEEDS)
        assert p == q

    # Linear residual identity. The suffix is any binary string starting in 0.
    out = OUT[1]+OUT[0]
    space = {}
    todo = []
    for k in (0,2):
        prefix = [] if not k else [2,0]
        x, y = [state(prefix + word(s,V) + [0]) for s in SEEDS]
        todo.append([b-a for a,b in zip(x,y)]+[-36-158*k, 2*(118+295*k), 2, 1])
    while todo:
        row = todo.pop()
        for i,v in sorted(space.items()):
            if row[i]:
                raw = [a*v[i]-row[i]*b for a,b in zip(row,v)]
                div = gcd(*raw)
                row = [a//div for a in raw] if div else raw
        if not any(row):
            continue
        space[next(i for i,w in enumerate(row) if w)] = row
        a,b,p,c = row[-4:]
        assert tuple(sum(w*v[j] for w,v in zip(row,out)) for j in (1,2,3)) == (a,b,0)
        for i in (0,1):
            todo.append(step(row,2*i)+[a-64*p*i,2*b+32*i*c,2*p,c])
    print("suffix residual rank",len(space))


def sieve_checks():
    rows = []
    for scale in [(1,1,1),covers()]:
        for t in K:
            y = [q*w for q,w in zip(scale,t)]
            for a,b in zip(A,L):
                vector = [sum(i*j for i,j in zip(y,v)) for v in [a,b,R]]
                assert vector[1]>0 and vector[2]>0 and gcd(*vector)==1
                rows.append(vector)
    assert len(set(tuple(v) for v in rows))==8
    for p in (3,5,7):
        assert all((v[0]+v[2])%p for v in rows)
    print("eight primitive coefficient triples and small primes OK")


if __name__=="__main__":
    support_witness()
    certify()
    sieve_checks()
