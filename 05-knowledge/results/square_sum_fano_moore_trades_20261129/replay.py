#!/usr/bin/env python3
"""Exact square-sum cycle voltages and small Moore chart checks."""
from collections import Counter
from itertools import combinations
from math import isqrt

def square(n):
    adj = [[] for _ in range(n + 1)]
    for x, y in combinations(range(1, n + 1), 2):
        k = isqrt(x + y)
        if k * k == x + y:
            c = 1 << (k - 2)
            adj[x].append((y, c))
            adj[y].append((x, c))
    return adj

def voltage(adj):
    pot, vectors, parent, witnesses = {}, {0}, {}, []
    for root in range(1, len(adj)):
        if root in pot:
            continue
        pot[root], parent[root] = 0, 0
        queue = [root]
        for x in queue:
            for y, c in adj[x]:
                if y not in pot:
                    pot[y], parent[y] = pot[x] ^ c, x
                    queue.append(y)
                z = pot[x] ^ c ^ pot[y]
                if z not in vectors:
                    def ancestry(w):
                        trail = []
                        while w:
                            trail.append(w)
                            w = parent[w]
                        return trail
                    a, b = ancestry(x), ancestry(y)
                    lca = next(w for w in a if w in b)
                    cycle = a[:a.index(lca)+1][::-1] + b[:b.index(lca)+1]
                    assert cycle[0] == cycle[-1] and len(set(cycle[:-1])) == len(cycle)-1
                    witnesses.append((z, cycle))
                    vectors |= {w ^ z for w in vectors}
    return vectors, witnesses

def simple_voltages(adj):
    edges=[(x,y,c) for x,row in enumerate(adj) for y,c in row if x<y]
    nbr=[[] for _ in adj]
    for i,(x,y,c) in enumerate(edges):
        nbr[x].append((y,i));nbr[y].append((x,i))
    pot={}
    zs=[]
    for x in range(1,len(adj)):
        if x in pot: continue
        pot[x]=0; q=[x]
        for u in q:
            for v,i in nbr[u]:
                if v not in pot:
                    pot[v]=pot[u]^(1<<i);q.append(v)
    for i,(u,v,c) in enumerate(edges):
        z=pot[u]^pot[v]^(1<<i)
        if z:zs.append(z)
    masks=[0]
    for z in zs:masks.extend([w^z for w in masks])
    ans=Counter()
    for w in masks[1:]:
        g={}
        vol=0
        check=w
        while check:
            l=check&-check;check^=l
            x,y,c=edges[l.bit_length()-1]
            g.setdefault(x,[]).append(y);g.setdefault(y,[]).append(x)
            vol^=c
        if any(len(row)!=2 for row in g.values()):continue
        start=next(iter(g))
        prev,x,n=0,start,0
        while True:
            n+=1
            step=next(y for y in g[x] if y!=prev)
            if step==start:break
            prev,x=x,step
        if n==len(g):ans[vol]+=1
    return ans

def spanning_cycles(adj):
    n = len(adj)-1
    masks = [sum(1<<(y-1) for y,c in row) for row in adj]
    counts = Counter()
    full = (1<<n)-1
    def dfs(x, seen, first, z):
        todo = full ^ seen
        if not todo:
            for y,c in adj[x]:
                if y == 1 and first < x:
                    counts[z^c] += 1
            return
        active = todo | 1 | (1<<(x-1))
        q = todo
        while q:
            bit = q & -q
            q ^= bit
            if (masks[bit.bit_length()] & active).bit_count() < 2:
                return
        for y,c in adj[x]:
            bit = 1<<(y-1)
            if todo & bit:
                dfs(y, seen|bit, first, z^c)
    for y,c in adj[1]:
        dfs(y, 1 | 1<<(y-1), y, c)
    return counts

def describe(z):
    return ''.join(str(k) for k in range(2,8) if z & (1<<(k-2))) or '0'

def main():
    ranks = [len(voltage(square(n))[0]).bit_length()-1 for n in range(1,33)]
    assert ranks == [0]*14+[1]*4+[2]+[3]*5+[4]*4+[5]*4
    print('rank jumps:', [(i+1,r) for i,r in enumerate(ranks) if i and ranks[i-1]!=r])
    for n in (15,19,20,25,29,32):
        v,w=voltage(square(n))
        print(n, [(describe(z), c) for z,c in w])
    v,w=voltage(square(32))
    assert v == {z for z in range(64) if (z & 0b101010).bit_count()%2 == 0}
    assert sum(map(len,square(32))) == 92
    assert all(min(map(len,square(n)[1:])) < 2 for n in range(15,25))
    assert all(not simple_voltages(square(n)) for n in range(3,15))
    for n in range(25,33):
        cs=spanning_cycles(square(n))
        assert cs == (Counter({0: 1}) if n == 32 else Counter())
        print('necklaces', n, [(describe(z),c) for z,c in sorted(cs.items())])
    expected={20:(4,4,0,1),21:(8,7,0,1),22:(18,8,2,2),
              25:(150,16,12,4),29:(1788,32,89,20),32:(6650,32,260,125)}
    for n,target in expected.items():
        cs=simple_voltages(square(n))
        profile=(sum(cs.values()),len(cs),cs[0],min(cs.values()))
        assert profile==target
        if n==20:
            a,b,c=(sum(1<<(int(d)-2) for d in label) for label in ('235','26','3456'))
            assert set(cs)=={a,b,a^b,c}
        print('simple cycles',n,profile)
    # Enumerate Klein missing-direction lines and their affine complements.
    lines={tuple(sorted((a,b,a^b))) for a,b in combinations(range(1,8),2)}
    assert len(lines)==7
    planes=[set(range(1,8))-set(l) for l in lines]
    for l,p in zip(lines,planes):
        assert len(p)==4
        for a in l:
            pairs={(min(x,x^a),max(x,x^a)) for x in p}
            assert len(pairs)==2 and all(x in p and y in p for x,y in pairs)
    # The trace forced on the positive nonconstant eigenspace.
    assert [(d, (-d*(1+s))%(r-s)) for d,r,s in [(3,1,-2),(7,2,-3),(57,7,-8)]]==[(3,0),(7,4),(57,9)]
    print('Fano lines and complements:', len(lines),len(planes))
    small_moore()

def hoffman_singleton():
    ans = [set() for _ in range(50)]
    def edge(i,j):
        ans[i].add(j)
        ans[j].add(i)
    for i in range(5):
        for x in range(5):
            edge(5*i+x, 5*i+(x+1)%5)
            edge(25+5*i+x, 25+5*i+(x+2)%5)
            for j in range(5):
                edge(5*i+x,25+5*j+(x+i*j)%5)
    return ans

def small_moore():
    adj = hoffman_singleton()
    for i,j in combinations(range(50),2):
        assert len(adj[i]&adj[j]) == int(j not in adj[i])
    root=0
    heads=sorted(adj[root])
    base=sorted(adj[heads[0]]-{root})
    singleton=lambda s: next(iter(s))
    sites=[base]+[[singleton(adj[b]&adj[h]) for b in base] for h in heads[1:]]
    chart={(i,j): tuple(sites[j].index(singleton(adj[x]&set(sites[j]))) for x in sites[i])
           for i,j in combinations(range(7),2)}
    assert all(chart[0,j]==tuple(range(6)) for j in range(1,7))
    tally=Counter()
    for a,b in combinations(range(6),2):
        t=list(range(6))
        t[a],t[b]=b,a
        changed={ij for ij,p in chart.items() if tuple(t[p[t[x]]] for x in range(6))!=p}
        n=len(set().union(*map(set,changed)))
        q=7-n
        assert q>=1 and n>=5 and len(changed)>=(n*(q+1)+1)//2
        tally[len(changed)]+=1
    assert tally=={12:15}
    print('Hoffman–Singleton normalized transpositions, changed pairs:',sorted(tally.items()))

if __name__=='__main__':
    main()
