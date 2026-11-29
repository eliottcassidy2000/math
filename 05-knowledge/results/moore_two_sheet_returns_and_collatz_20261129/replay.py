#!/usr/bin/env python3
"""Exact insertion spectra for one common apex, starting from a Petersen unit flip."""
from collections import Counter

P = (644,465,906,851,229,655,549,840,113,274)
FLIP = (1,5)

def tables(rows):
    n = len(rows)
    full = (1<<n)-1
    rev = [sum(1<<i for i in range(n) if rows[i]>>j&1) for j in range(n)]
    def dp(adj):
        a = [[0]*n for _ in range(full+1)]
        for i in range(n):
            a[1<<i][i] = 1
        for mask in range(1,full+1):
            for i,v in enumerate(a[mask]):
                nxt = adj[i]&~mask if v else 0
                while nxt:
                    b = nxt&-nxt
                    a[mask|b][b.bit_length()-1] += v
                    nxt ^= b
        return a
    end, start = dp(rows), dp(rev)
    cut = [[0]*n for _ in range(n)]
    for mask in range(1,full):
        for i,v in enumerate(end[mask]):
            nxt = full^mask if v else 0
            while nxt:
                b = nxt&-nxt
                j = b.bit_length()-1
                cut[i][j] += v*start[full^mask][j]
                nxt ^= b
    return start[full],end[full],cut

def insert(rows, mask):
    n = len(rows)
    return tuple(x | ((1<<n) if not(mask>>i&1) else 0) for i,x in enumerate(rows))+(mask,)

def flip(rows, edge=FLIP):
    a,b=edge
    return tuple(r ^ ((1<<b) if i==a else (1<<a) if i==b else 0) for i,r in enumerate(rows))

def spectrum(rows, edge=FLIP):
    n=len(rows)
    left,right = tables(rows), tables(flip(rows,edge))
    def score(t,mask):
        start,end,cut=t
        return sum(start[j] if mask>>j&1 else end[j] for j in range(n))+sum(
            cut[i][j] for i in range(n) if not(mask>>i&1) for j in range(n) if mask>>j&1)
    return [(mask,score(left,mask),score(right,mask)) for mask in range(1<<n)]

from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache

def count(rows):
    return sum(tables(rows)[1])

def sharp(rows):
    grounds = [frozenset(a) for a in combinations(range(5),2)]
    p = [sum(1<<j for j in range(10) if not(g&grounds[j])) & rows[i]
         for i,g in enumerate(grounds)]
    assert all(x.bit_count() in (1,2) for x in p)
    return sum(1 for a,b in enumerate(p) for j in range(10) if b>>j&1
                for k in range(10) if p[j]>>k&1 and rows[k]>>a&1)

def packs(rows):
    n=len(rows)
    cycles=Counter()
    def ext(first,last,used):
        if used.bit_count()>=3 and used.bit_count()%2 and (rows[last]>>first)&1:
            cycles[used]+=1
        avail=rows[last]&~used&~((1<<(first+1))-1)
        while avail:
            b=avail&-avail
            avail^=b
            ext(first,b.bit_length()-1,used|b)
    for i in range(n):
        ext(i,i,1<<i)
    @lru_cache(None)
    def pack(mask,k):
        if k==0: return 1
        if mask.bit_count()<3*k: return 0
        i=mask&-mask
        return pack(mask^i,k)+sum(v*pack(mask^s,k-1) for s,v in cycles.items()
                                   if s&i and mask&s==s)
    return tuple(pack((1<<n)-1,k) for k in range(1,n//3+1))

def quadratic():
    for c,start,sign in ((F(-29,16),(F(1,2),F(1,4)),1),
                         (F(-71,48),(F(-1),F(1,12)),-1)):
        a,b=start
        trace_product=F(1)
        period=[]
        for i in range(6):
            period.append((a,b))
            if i<3: trace_product*=2*a
            a,b=a*a+33*b*b+c,2*a*b
        assert (a,b)==start and trace_product==sign
        assert period[3]==(start[0],sign*start[1])
        assert len(set(period))==(6 if sign==-1 else 1)
        print('quadratic',c,'trace product',trace_product,'points',period[:3])
    c=F(-29,16)
    x=F(-1,4)
    for y in (F(-7,4),F(5,4),F(-1,4)):
        x=x*x+c
        assert x==y

def hoffman_singleton():
    # Five pentagons with steps ±1, five pentagrams with steps ±2.
    # Cross-edges are the affine equation y=x+ij mod 5.
    adj=[set() for i in range(50)]
    def add(a,b):
        adj[a].add(b)
        adj[b].add(a)
    for i in range(5):
        for x in range(5):
            add(5*i+x,5*i+(x+1)%5)
            add(25+5*i+x,25+5*i+(x+2)%5)
            for j in range(5):
                add(5*i+x,25+5*j+(x+i*j)%5)
    assert all(len(s)==7 for s in adj)
    assert all(len(adj[x]&adj[y])==int(y not in adj[x])
               for x,y in combinations(range(50),2))
    tested=0
    for r in range(50):
        heads=sorted(adj[r])
        branch={x:i for i,v in enumerate(heads) for x in adj[v]-{r}}
        for x,y in combinations(sorted(branch),2):
            if branch[x]==branch[y] or y in adj[x]: continue
            z,=adj[x]&adj[y]
            omit={branch[x],branch[y],branch[z]}
            first={branch[u]:u for u in adj[x] if u in branch and branch[u] not in omit}
            last={branch[u]:u for u in adj[y] if u in branch and branch[u] not in omit}
            pi={k:l for k,u in first.items() for l,v in last.items() if v in adj[u]}
            assert len(pi)==4 and pi.keys()==set(pi.values())
            k=min(pi)
            assert len({k,pi[k],pi[pi[k]],pi[pi[pi[k]]]})==4
            tested+=1
    assert tested==31500
    print('Hoffman–Singleton:',tested,'four-cycles of internal branch transport, zero exchanges')

def test():
    quadratic()
    hoffman_singleton()
    assert all(2*s*(54-3*(s-2)//2)>=216 for s in range(2,37))
    edge = (3,7)
    core = (402,900,585,275,166,15,315,620,692,121)
    w = insert(core,48)
    assert w==(1426,1924,1609,1299,166,15,1339,1644,1716,1145,48)
    assert (count(core),count(flip(core,edge)))==(14185,14211)
    assert (count(w),count(flip(w,edge)))==(48905,48903)
    assert (48,48905,48903) in spectrum(core,edge)
    for a,b,e in [(P,flip(P),FLIP),(flip(w,edge),w,edge)]:
        assert sharp(a)==sharp(b)==20 and a!=b
        pa,pb=packs(a),packs(b)
        lo,hi=count(a),count(b)
        assert (lo,hi)==tuple(1+sum((2<<j)*u for j,u in enumerate(p)) for p in (pa,pb))
        m=(lo+hi)//2
        print('unit',e,lo,m,hi,'packs',pa,pb,'differences',tuple(y-x for x,y in zip(pa,pb)))
    l,h=48903,48905
    assert (l+h)//2%24==16
    print('Collatz +', (3*l+1)//2,(3*h+1)//4, 'Collatz -', (3*l-1)//4,(3*h-1)//2)

if __name__=='__main__':
    test()
