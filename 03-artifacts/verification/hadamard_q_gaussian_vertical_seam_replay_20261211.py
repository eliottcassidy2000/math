"""Exact norm replay for the cyclotomic seam valuation (stdlib only)."""
from math import gcd, prod

def exactquot(f, g):
    f = f[:]
    out = [0]*(len(f)-len(g)+1)
    for j in range(len(out)-1,-1,-1):
        out[j] = f[j+len(g)-1]
        for i,c in enumerate(g):
            f[i+j] -= c*out[j]
    assert not any(f)
    return out

def det(a):
    a = [row[:] for row in a]
    sign, last, n = 1, 1, len(a)
    for k in range(n-1):
        t = next((i for i in range(k,n) if a[i][k]), None)
        if t is None:
            return 0
        if t != k:
            a[k],a[t] = a[t],a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                q,r = divmod(pivot*a[i][j]-a[i][k]*a[k][j], last)
                assert r == 0
                a[i][j] = q
            a[i][k] = 0
        last = pivot
    return sign*a[-1][-1]

def rem(f,g):
    f = f[:] + [0]*max(0,len(g)-1-len(f))
    for j in range(len(f)-len(g),-1,-1):
        c = f[j+len(g)-1]
        for i,x in enumerate(g):
            f[j+i] -= c*x
    return f[:len(g)-1]

def norm(f,g):
    cols = [rem([0]*j+f,g) for j in range(len(g)-1)]
    return abs(det(list(zip(*cols))))

def expected(d,e,phi):
    g = gcd(d,e)
    if g != min(d,e):
        return 1
    ratio = max(d,e)//g
    p = next((k for k in range(2,ratio+1) if ratio%k == 0))
    while ratio%p == 0:
        ratio //= p
    return p**(len(phi[g])-1) if ratio == 1 else 1

def run(cut=30):
    phi = [[]]
    for n in range(1,cut+1):
        f = [-1]+[0]*(n-1)+[1]
        for j in range(1,n):
            if n%j == 0:
                f = exactquot(f,phi[j])
        phi.append(f)
    for d in range(1,cut+1):
        for e in range(1,cut+1):
            if e != d:
                assert norm(phi[e],phi[d]) == expected(d,e,phi), (d,e)
    def indices(n,k):
        return {d for d in range(2,n+1) if k%d > n%d}
    a,b = indices(18,1),indices(18,6)
    common = a&b
    assert common == {9,18}
    A,B = a-common,b-common
    assert A == {2,3,6}
    assert prod(sum(c*x**i for i,c in enumerate(phi[d])) for d in B for x in [-1]) == 28
    assert prod(expected(2,e,phi) for e in B) == 28
    assert prod(expected(3,e,phi) for e in B) == 25
    assert prod(expected(6,e,phi) for e in B) == 1
    print(cut*(cut-1), "ordered norms; sparse-bank index 700")
if __name__ == "__main__":
    run()
