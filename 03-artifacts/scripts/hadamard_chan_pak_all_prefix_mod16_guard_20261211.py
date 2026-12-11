"""Finite all-prefix certificate for the fixed-length dyadic suffix selector."""
from pathlib import Path
from runpy import run_path
from itertools import product

D=run_path(str(Path(__file__).with_name(
    'hadamard_chan_pak_exponential_fixed_order_plus_two_prefix_20261211.py')))['D']

def make():
    maps=[[],[]]
    terminal=[]
    starts=[]
    for powers,c in D.items():
        if not sum(powers):
            continue
        f=[i for i,e in enumerate(powers) for _ in range(e)]
        n=3**len(f)
        off=len(terminal)
        starts.append(off)
        for z in range(n):
            stamps=[z//3**i%3 for i in range(len(f))]
            terminal.append(c if all(t!=0 if x<2 else t==2 for x,t in zip(f,stamps)) else 0)
            for b in range(2):
                maps[b].append(tuple(off+z+(1+b-t)*3**i
                    for i,(x,t) in enumerate(zip(f,stamps))
                    if t!=0 or b==0 or x not in (1,3)))
    return maps,terminal,starts

def automaton(m):
    maps,terminal,starts=make()
    assert len(terminal)==1227
    def step(z,b):
        return bytes(sum(z[j] for j in row)%m for row in maps[b])
    e=bytes(x%m for x in terminal)
    for _ in range(12):
        e=step(e,1)
    states=[e]
    ind={e:0}
    edges=[]
    labels=[]
    for z in states:
        labels.append(sum(z[k] for k in starts)%m)
        tr=[]
        for b in range(2):
            x=step(z,b)
            if x not in ind:
                ind[x]=len(states)
                states.append(x)
            tr.append(ind[x])
        edges.append(tr)
    raw=len(states)
    p=labels[:]
    N=0
    while True:
        ind={}
        q=[]
        for i,e in enumerate(edges):
            key=(p[i],p[e[0]],p[e[1]])
            q.append(ind.setdefault(key,len(ind)))
        p=q
        if N==len(ind):
            break
        N=len(ind)
    new=[None]*N
    out=[None]*N
    for i,e in enumerate(edges):
        new[p[i]]=[p[e[0]],p[e[1]]]
        out[p[i]]=labels[i]
    return raw,new,out,p[0]

def advance(E,S,b):
    return frozenset(E[x][b] for x in S)

def suffix(E,start,k):
    S=frozenset([start])
    for _ in range(k):
        S=advance(E,S,0)|advance(E,S,1)
    return S

for m,k,nraw,nmin,nsets,prior in [
    (8,5,256,64,79,'AA'), (16,7,16384,1024,29711,'AABBBB')]:
    raw,E,out,start=automaton(m)
    assert raw==nraw and len(E)==nmin
    S=suffix(E,start,k)
    states=[S]
    seen={S}
    for S in states:
        assert {out[x] for x in S}==set(range(1,m,2))
        for b in range(2):
            V=advance(E,S,b)
            if V not in seen:
                seen.add(V)
                states.append(V)
    assert len(states)==nsets
    S=suffix(E,start,k-1)
    for b in reversed(prior):
        S=advance(E,S,b=='B')
    assert len({out[x] for x in S})==m//2-1
    print(m,k,raw,nmin,nsets,prior,sorted({out[x] for x in S}))
