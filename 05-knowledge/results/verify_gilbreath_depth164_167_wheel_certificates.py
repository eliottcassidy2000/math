#!/usr/bin/env python3
import base64,json,sys,zlib
from pathlib import Path
from math import isqrt

def setup(word,cap):
    a=[0]
    for x in word: a.append(a[-1]+int(x))
    A=set(a); L=[x for x in range(a[-1]+1) if x not in A]
    P=[p for p in range(3,cap+1,2) if all(p%d for d in range(2,isqrt(p)+1))]
    opts={};cover={}; hit={x:[] for x in L}
    for p in P:
        bad={x%p for x in A}
        opts[p]=[r for r in range(p) if r not in bad]
        assert opts[p], (p, "inadmissible")
        for r in opts[p]:
            C=[i for i,x in enumerate(L) if x%p==r]
            cover[p,r]=sum(1<<i for i in C)
            for i in C: hit[L[i]].append((p,r))
    R=(1<<len(L))-1
    fixed={p:rr[0] for p,rr in opts.items() if len(rr)==1}
    for p,r in fixed.items(): R&=~cover[p,r]
    return a,L,opts,cover,hit,R,fixed

def bits(r):
    while r:
        k=r&-r
        yield k.bit_length()-1
        r^=k

def check_low(word,cert):
    cap=cert["cap"];a,L,opts,cover,hit,R,fixed=setup(word,cap)
    available=set(opts)-set(fixed)
    assert cap in available
    nodes=weighted=dead=0; smallest=None
    coord={x:i for i,x in enumerate(L)}
    def check(r,U,node):
        nonlocal nodes,weighted,dead,smallest
        nodes+=1
        assert r
        key=node[0]
        if key=="w":
            assert len(node)==2
            w=node[1]; assert len(w)==r.bit_count() and all(type(x)==int and x>=0 for x in w)
            W=dict(zip(bits(r),w))
            v=sum(max(sum(W[i] for i in bits(cover[p,c]&r)) for c in opts[p]) for p in U)
            margin=sum(w)-v; assert margin>0
            weighted+=1; smallest=margin if smallest is None else min(smallest,margin)
            return
        assert key in ("s","x") and node[1] in coord
        x=node[1]; assert (r>>coord[x])&1
        possible={(p,c) for p,c in hit[x] if p in U}
        if key=="x":
            assert len(node)==2 and not possible
            dead+=1
            return
        assert len(node)==3
        kids=node[2]
        assert possible and {(p,c) for p,c,_ in kids}==possible and len(kids)==len(possible)
        for p,c,child in kids: check(r&~cover[p,c],U-{p},child)
    reps=cert["branches"]
    assert all(c in opts[cap] for c,_ in reps)
    actual={cover[cap,c]&R for c in opts[cap]}
    assert {cover[cap,c]&R for c,_ in reps}==actual and len(reps)==len(actual)
    for c,child in reps: check(R&~cover[cap,c],available-{cap},child)
    assert [nodes,weighted,dead]==cert["stats"]
    return {"excluded_cutoff":cap,"root_masks":len(reps),"nodes":nodes,"weights":weighted,"minimum_margin":smallest}

def check_upper(word,cap,pairs):
    a,L,opts,cover,hit,R,fixed=setup(word,cap)
    row=list(map(int,word)); depth=len(row)-1
    while len(row)>1:row=[abs(x-y) for x,y in zip(row,row[1:])]
    assert row==[6]
    D=dict(pairs)
    assert len(D)==len(pairs)
    assert all(p in opts and r in opts[p] for p,r in D.items())
    D.update(fixed)
    assert cap in D
    U=(1<<len(L))-1
    for p,r in D.items(): U&=~cover[p,r]
    assert U==0
    return {"depth":depth,"upper_cutoff":cap,"cover_primes":len(D)+1}

def main():
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("gilbreath_depth164_167_wheel_certificates.b64")
    records=json.loads(zlib.decompress(base64.b64decode(path.read_text())))
    out=[]
    for row in records:
        print({**check_low(row["word"],row["lower"]),**check_upper(row["word"],*row["upper"])})
if __name__=="__main__":main()
