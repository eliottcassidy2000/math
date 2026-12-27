"""Standalone certificates for torus-circle-burnside.md."""
from collections import Counter
from itertools import product, permutations, combinations
from math import gcd, isqrt


def check(ok):
    if not ok:
        raise ArithmeticError("circle or Burnside check failed")


def orbit(x, y):
    return {(a*u,b*v) for u,v in ((x,y),(y,x)) for a,b in product((-1,1),repeat=2)}


def binary(k):
    return (2**(8*k)+5*2**(4*k)+2*2**(2*k))//8


def direct(points):
    pts = sorted(points)
    seen = set()
    classes = 0
    transforms = [[pts.index((sx*(y if swap else x),sy*(x if swap else y))) for x,y in pts]
                  for sx,sy,swap in product((-1,1),(-1,1),(0,1))]
    for mask in range(2**len(pts)):
        if mask in seen:
            continue
        classes += 1
        seen.update(sum(1<<j for i,j in enumerate(T) if mask>>i&1) for T in transforms)
    return classes


def divisors(m):
    return [d for i in range(1,isqrt(m)+1) if m%i==0
            for d in ((i,) if i*i==m else (i,m//i))]


def disk(t):
    t = int(t)
    return sum(2*isqrt(t-x*x)+1 for x in range(-isqrt(t),isqrt(t)+1))


def arithmetic():
    prime = set()
    split, gauss, full = set(), set(), set()
    checked = 0
    for n in range(1,101):
        M = n*n+2*n
        G = Counter()
        GP = Counter()
        for x in range(1,n+1):
            for y in range(1,x):
                m = x*x+y*y
                if n*n<m<=M and m%2:
                    G[m] += 1
                    GP[m] += gcd(x,y)==1
        check(8*sum(G.values())==disk(M)-disk(n*n)-disk(M//2)+disk(n*n//2))
        for m in range(n*n+1,M+1):
            if not m%2:
                continue
            checked += 1
            D = divisors(m)
            p = len(D)==2
            if p:
                prime.add(m)
            S = [((d+m//d)//2,(m//d-d)//2) for d in range(1,n+1) if m%d==0]
            check(all(x>y>0 and x*x-y*y==m for x,y in S))
            check(2*len(S)==len(D))
            check(len(S)-G[m]==sum(d%4==3 for d in D))
            SP = sum(gcd(x,y)==1 for x,y in S)
            w = len([d for d in D if d in prime])
            check(SP==2**(w-1))
            check(GP[m]==(SP if all(d%4==1 for d in D) else 0))
            check((binary(len(S))%2==1)==p)
            check((binary(SP)%2==1)==(w==1))
            for k in (G[m], GP[m], len(S), SP):
                if k:
                    B = binary(k)
                    check((B&-B)==1<<(2*k-2))
            if n>=2:
                mask=set()
                for x,y in S:
                    key=(x-y+1)//2
                    check(0<key<n)
                    mask.update(orbit(n,key))
                check(len(mask)==8*len(S))
            if m<=100:
                if binary(SP)%2:
                    split.add(m)
                if GP[m] and binary(GP[m])%2:
                    gauss.add(m)
                if G[m] and binary(G[m])%2:
                    full.add(m)
    below100 = {2}|{p for p in prime if p<=100}
    check(len(below100)==25 and split-below100=={27} and below100-split=={2})
    check(gauss=={p for p in below100 if p%4==1} and len(gauss)==11)
    check(full-gauss=={45})
    print("Odd labels in open square cells 1 through 100:",checked)
    print("Primitive split, first hundred:",sorted(split))
    print("Primitive Gaussian, first hundred:",sorted(gauss))
    print("Full Gaussian extras:",sorted(full-gauss))
    W = [(x,y) for x in range(1,33) for y in range(1,x) if x*x+y*y==1025]
    check(W==[(25,20),(31,8),(32,1)])
    print("Eighth turns at 1025:",[(x-y,x+y) for x,y in W])


def paths(n, keys):
    V = list(range(1-n,-1))+[-n,-1,0,1,n]+list(range(2,n))
    free = [(a,b) for k in keys for a,b in product((-k,k),(-n,n))]
    fixed = {(i,j) for i,j in combinations(V,2) if (i,j) not in free and (j,i) not in free}
    hist = Counter()
    classes = Counter()
    counts = {}
    for bits in product((0,1),repeat=len(free)):
        E = fixed|{(i,j) if b else (j,i) for b,(i,j) in zip(bits,free)}
        check(len(E)==len(V)*(len(V)-1)//2)
        H = sum(all((i,j) in E for i,j in zip(p,p[1:])) for p in permutations(V))
        counts[bits]=H
        hist[H]+=1
        img = tuple(int((-j,-i) in E) for i,j in free)
        if bits<=img:
            classes[H]+=1
        else:
            check(counts[img]==H)
    check(sum(classes.values())==(16**len(keys)+4**len(keys))//2)
    if n==2:
        check(hist=={1:4,3:2,5:4,9:2,13:2,15:2})
        check(classes=={1:3,3:1,5:2,9:1,13:2,15:1})
        check((counts[(0,0,0,0)],counts[(0,0,0,1)])==(3,5))
        print("Five-site H histogram and reversal orbits:",sorted(hist.items()),sorted(classes.items()))
    A = sum(counts.values())
    check(A%16==8*(len(keys)==1))
    print("Order, packets, total Hamiltonian paths, residue:",len(V),keys,A,A%16)


if __name__=="__main__":
    check(direct(orbit(32,32))==6)
    for k in (1,2):
        check(direct(set().union(*(orbit(3,y) for y in range(1,k+1))))==binary(k))
    print("Direct binary counts on the diagonal, one and two free orbits:",6,binary(1),binary(2))
    arithmetic()
    paths(2,[1])
    paths(3,[1])
    paths(3,[1,2])
