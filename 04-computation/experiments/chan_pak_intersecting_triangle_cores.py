"""Exact checks for the odd-cycle companion and triangle-core reduction."""
from functools import lru_cache
from itertools import combinations, permutations


def matrices(n):
    edges=list(combinations(range(n),2))
    for m in range(1<<len(edges)):
        a=[0]*n
        for i,(u,v) in enumerate(edges):
            if m>>i & 1:u,v=v,u
            a[u]|=1<<v
        yield tuple(a)

def tri(a):
    for i,j,k in combinations(range(len(a)),3):
        if (a[i]>>j&1)==(a[j]>>k&1)==(a[k]>>i&1):
            yield (1<<i)+(1<<j)+(1<<k)

def good(t):
    """True for pairwise intersecting triples with no common point."""
    if not t:return False
    c=t[0]
    for x in t:c&=x
    return not c and all(x&y for x,y in combinations(t,2))

def permute(a,p):
    return tuple(sum(((a[i]>>j)&1)<<k for k,j in enumerate(p)) for i in p)

def extremes(n):
    """One representative per vertex-minimal core on n names."""
    seen=set()
    for a in matrices(n):
        if a in seen:continue
        t=list(tri(a))
        if not good(t):continue
        if any(good([x for x in t if not x>>i&1]) for i in range(n)): continue
        seen.update(permute(a,p) for p in permutations(range(n)))
        yield a

def attach(a,x):
    n=len(a)
    return tuple(v+((1-(x>>i&1))<<n) for i,v in enumerate(a))+(x,)


B = (14, 20, 24, 18, 1)
E = (12, 21, 24, 18, 1)
R = (6, 12, 24, 17, 3)


def check(v):
    if not v:
        raise ArithmeticError("failed exact check")


def H(a):
    @lru_cache(None)
    def go(m,i):
        if not m:
            return 1
        return sum(go(m^(1<<j),j) for j in range(len(a)) if m&a[i]&(1<<j))
    return sum(go(((1<<len(a))-1)^(1<<i),i) for i in range(len(a)))


def check_cores():
    check(list(extremes(5)) == [B,E,R])
    check(list(extremes(6)) == [])
    for a, expected, pairs in [
        (B, [1,14,15,17], [(15,14),(17,1)]),
        (E, [1,17,21,23], list(combinations([23,21,17,1],2))),
        (R, [], []),
    ]:
        masks = [x for x in range(1,31) if good(list(tri(attach(a,x))))]
        check(masks == expected)
        actual = [(x,y) for x in masks for y in masks
                  if good(list(tri(attach(attach(a,x),y))))]
        check(sorted(actual) == sorted(pairs+[(x,x) for x in masks]))
        print("core", a, "H", H(a), "transitive exterior mask pairs", actual)
    # Check all corresponding positive and negative controls.
    for a, chain in [(B,(15,14)), (B,(17,1)), (E,(23,21,17,1))]:
        for x in chain:
            # The designated seed vertex with the same other comparisons.
            i = {15:0,14:0,17:4,1:4,23:1,21:1}[x]
            check((x | 1<<i) == (a[i] | 1<<i))
        def rec(b,k):
            check(good(list(tri(b))))
            r = len(b)-5
            check(H(b) == (18*(1<<r)-3 if a==B else 12*(1<<r)+1))
            if r<4:
                for j in range(k,len(chain)):
                    rec(attach(b,chain[j]),j)
        rec(a,0)
    check(H(R)==15)


def g(w):
    z=1
    while w:
        u=w>>1
        if not w&1:
            z+=u+(u&1)
        w=u
    return z


def flip(c,m):
    return ((1<<m)-1)^int(format(c,'0%db'%m)[::-1],2)


def hits(T):
    """All reduced one-apex words for odd T >= 3."""
    m=T.bit_length()//2
    N=1<<m
    G=[1]
    for i in range(1,max(N,T//(N//2)+1)):
        j=i//2
        G.append(G[j]+(0 if i&1 else j+(j&1)))
    out=[]
    for c in range(N//2,N):
        for a in range((T-2)//(c+1),T//c+1):
            if a*c+G[a]+G[c]-1+(a&c&1)==T:
                w=a*N+flip(c,m)
                check(g(w)==T and w>0 and not w&1)
                out.append(w)
    return sorted(out)


def check_exclusive():
    # Three cyclic triples, with A -> B -> C -> A.
    v = range(9)
    seed = tuple(sum(1 << j for j in v if (
        (j-i) % 3 == 1 if i//3 == j//3 else (j//3-i//3) % 3 == 1))
        for i in v)
    abc = [7, 56, 448]
    def active(a, i):
        return [m for m in abc if any(t & (1<<i) and not (t & m)
                                        for t in tri(a))]
    # y beats A,B and x. The later x only beats A.
    a = attach(attach(seed, 63), 7)
    check(active(a, 9) == [7] and active(a, 10) == [448])
    # Reverse the edge y -> x. The resulting triangle through B
    # makes y active in the deletion of C and x in that of A.
    b = attach(attach(seed, 63), 7 | (1<<9))
    check(active(b, 9) == active(b, 10) == [7,448])


def check_words():
    for w in range(2,512,2):
        s=bin(w)[2:]
        n=len(s)
        a=[(1<<n)-(1<<(i+1)) for i in range(n)]
        x=int(s[::-1],2)
        check(H(attach(a,x)) == g(w) == g(flip(w,n)))
        check(g(w)<=w+1)
        for m in range(1,n+1):
            c=flip(w%(1<<m),m)
            p=w>>m
            check(g(w)==p*c+g(p)+g(c)-1+(p&c&1))
    for t in range(3,2000,2):
        check(hits(t)==[w for w in range(2,2*t+2,2) if g(w)==t])
    expected={2:2,8:2,9:2,12:2,13:2,14:6,16:4,17:2,19:4}
    for j in range(25):
        t=7*3**j
        words=hits(t)
        check(len(words)==expected.get(j,0))
        check(sorted(flip(w,w.bit_length()) for w in words)==words)
        if words:
            print("j =",j,"H =",t,"words",words)


if __name__=="__main__":
    check_cores()
    check_exclusive()
    check_words()
