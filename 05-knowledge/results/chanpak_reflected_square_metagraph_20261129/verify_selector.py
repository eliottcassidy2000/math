"""Exhaustive binary-weight check and direct Hamilton-order DP for a selected word."""
from itertools import combinations, product


def getweights(a):
    n = len(a)
    return [
        1 + sum(a[j] << (i-j-2) for j in range(i-1))
        + sum((1-a[j]) << (j-i-2) for j in range(i+2,n))
        for i in range(n)
    ]


def gram(a, i, j):
    l, r = ((0,)+a[:i], a[j+1:]+(1,))
    p, xi, t, eta, q = l[:-1],l[-1],a[i+1:j],r[0],r[1:]
    value = lambda s: sum(b << k for k,b in enumerate(reversed(s)))
    diff = value(p)-value(tuple(1-b for b in reversed(q)))
    gap=j-i
    if gap == 1: return diff == 2-xi-eta
    if gap == 2: return xi == eta == 0 and diff == 1
    if xi == eta or diff: return False
    if gap == 3: return t == (1,1)
    if gap == 4: return t in ((0,1,1),(1,0,1),(1,1,0))
    return t == (1,)+(0,)*(gap-3)+(1,)


def ham(a,b,seam):
    n=len(a)
    rows=[sum(1<<j for j in range(i+1,n)) for i in range(n)] + [0,0]
    for i in range(n):
        for k,word in ((n,a),(n+1,b)):
            if word[i]=='1':rows[k] |= 1<<i
            else: rows[i] |= 1<<k
    rows[n+seam] |= 1<<(n+1-seam)
    size=1<<(n+2)
    dp=[[0]*(n+2) for _ in range(size)]
    for i in range(n+2): dp[1<<i][i]=1
    for m in range(1,size):
        for i,z in enumerate(dp[m]):
            if not z:continue
            avail=rows[i]&~m
            while avail:
                l=avail&-avail;avail-=l
                dp[m|l][l.bit_length()-1]+=z
    return sum(dp[-1])


if __name__ == "__main__":
    checked=0
    for n in range(2,14):
        for a in product((0,1),repeat=n):
            w=getweights(a)
            for i,j in combinations(range(n),2):
                if a[i]!=0 or a[j]!=1:continue
                assert gram(a,i,j)==(w[j]-w[i]==1)
                checked+=1
    assert (ham("10011110","10111010",0),ham("10011110","10111010",1)) == (999,1001)
    print("Grammar checked on",checked,"exchanges; direct DP confirmed 999,1001.")
