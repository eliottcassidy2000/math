#!/usr/bin/env python3
from itertools import product
from math import gcd,isqrt,lcm

def edges(n):
    return [(a,b) for a in range(1,n+1) for b in range(a+1,n+1) if isqrt(a+b)**2==a+b]

def cycle_edges(c):
    return [tuple(sorted((a,b))) for a,b in zip(c,c[1:]+c[:1])]

def witness(n,cycles,side):
    E=set(edges(n))
    packed=[e for c in cycles for e in cycle_edges(c)]
    assert all(len(c)%2 and len(set(c))==len(c) for c in cycles)
    assert len(set(packed))==len(packed) and set(packed)<=E
    left=sorted((a,b) for a,b in E if (a in side)==(b in side))
    assert len(left)==len(cycles)
    print(n,'bipartization',len(left),'delete',left)
    return left
witness(25,[[1,3,13,12,24],[1,8,17,19,6,10,15]],
        {2,4,6,8,9,11,13,15,18,20,22,24})
witness(29,[[1,3,13,12,24],[1,8,28,21,15],[7,9,16,20,29]],
        {3,5,7,8,10,12,14,16,19,21,23,25,27})
witness(32,[[6,19,30],[1,3,6,10,15],[7,9,16,20,29],[1,8,17,32,4,12,24],
            [2,7,18,31,5,11,14]],{3,5,8,10,12,14,16,18,19,21,23,25,27,29,32})
for n in range(1,33):
    E=set(edges(n))
    tri=[(a,b,c) for a,b in E for c in range(b+1,n+1) if (a,c) in E and (b,c) in E]
    assert tri==([] if n<30 else [(6,19,30)])
    A=[sum(1<<(b-1) for b in range(1,n+1) if tuple(sorted((a,b))) in E) for a in range(1,n+1)]
    P=C=0; N=(1<<n)-1
    def dfs(s,v,r):
        global P,C
        if not r:
            if v>s:P+=1
            if s==0 and A[v]&1:C+=1
            return
        mask=A[v]&r
        while mask:
            bit=mask&-mask;mask^=bit
            dfs(s,bit.bit_length()-1,r^bit)
    for s in range(n):dfs(s,s,N^(1<<s))
    expected={15:1,16:1,17:1,23:3,25:10,26:12,27:35,28:52,29:19,30:20,31:349,32:392}.get(n,0)
    assert P==expected
    assert C==(2 if n==32 else 0)
print('Hamiltonian census through 32 verified.')
moduli=(9,25,49)
orders=tuple(next(i for i in range(1,q) if pow(2,i,q)==1) for q in moduli)
assert orders==(6,20,21)
period=lcm(*orders)
phase=[[(a,d) for a in range(d)] for d in orders]
assert max(sum(any(e%d==a for a,d in t) for e in range(period)) for t in product(*phase))==110
assert tuple(20827%q for q in moduli)==(1,2,2)
def sqfree(x):
    return not any(x%(p*p)==0 for p in range(2,isqrt(x)+1))
assert [n for n in range(5,33,2) if not sqfree(n-2) and not sqfree(n-4)]==[29]
assert [2**k-1 for k in range(1,15) if isqrt(3*2**k+1)**2==3*2**k+1]==[7,15]
def phi(n):return sum(gcd(n,k)==1 for k in range(1,n+1))
for a,m in [(8,15),(16,17),(20,25)]:
    assert next(n for n in range(1,33) if phi(n)==a)==m
print('First double block, order phases, and least totient lifts verified.')
