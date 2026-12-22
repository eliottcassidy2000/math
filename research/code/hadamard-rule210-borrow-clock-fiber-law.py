#!/usr/bin/env python3
"""Exact finite census and factorial moments for N=h+2^wt(h)-1."""
from math import comb
from fractions import Fraction
from collections import Counter

def C(n,k):
    return comb(n,k) if 0 <= k <= n else 0

def moments(m):
    # M=N+1 is uniform on [0,2^m). For positive h, wt(h)>=1.
    ans=[1<<m]
    for r in range(1,m+1):
        total=0
        for w in range(1,m+1):
            def rec(t,L,depth):
                if depth==r:
                    return C(m-L,w-r)
                return sum(rec(u*2,L+u,depth+1)
                    for u in range(t,(m-w+2)//2+1))
            total+=rec(max(1,3-w),0,0)
        if not total: break
        ans.append(total)
    return ans

def brute(m):
    cnt=[0]*(1<<m)
    for h in range(1,1<<m):
        M=h+(1<<h.bit_count())
        if M<len(cnt): cnt[M]+=1
    return Counter(cnt)

for m in range(1,17):
    freq=brute(m)
    B=moments(m)
    assert B==[sum(C(k,r)*v for k,v in freq.items())
               for r in range(max(freq)+1)]
    print(m,sorted(freq.items()))

B=[Fraction(1)]
for r in range(1,9):
    B.append(B[-1]*2**(2**(r-1)-1)/ (2**(2**r-1)-1))
    # Fraction division above is exact.
for k in range(5):
    P=sum((-1)**(r-k)*C(r,k)*B[r] for r in range(k,len(B)))
    print(k,float(P))
assert B[1]==1 and B[2]==Fraction(2,7)
