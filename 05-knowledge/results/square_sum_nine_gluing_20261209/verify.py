"""Solver-free verifier/expander for the marked scale-nine gluing table."""
import json
from collections import defaultdict
from math import isqrt
from pathlib import Path
import sys

def require(test, what):
    if not test:
        raise ValueError(what)

def is_square(x):
    return x > 0 and isqrt(x)**2 == x

def wanted(p,d,c):
    return int(9 + (c if p else -c) <= d)

def marked(s):
    return [[1,3,1]] + s["marks"]

def endpoint(s, p):
    return s["ends"][p]

def check_state(s):
    require(len(s["ends"])==2 and len(set(s["ends"]))==2, "distinct endpoints")
    require(len(s["marks"])==2 and {frozenset(e[:2]) for e in s["marks"]}
            == {frozenset((2,7)), frozenset((4,12))}, "cut palette")
    require(all(q in (0,1) for _,_,q in s["marks"]), "valid port parity")
    require(all(5 <= b <= 22 and b not in {7,12} for b in s["ends"]), "endpoint alphabet")

def atoms(s,p,d, physical=None):
    # A record is (offset or None, parity at original first vertex,
    # parity of its length, labels or formal boundary).
    A=[(None,0,1,[v]) for v in range(1,5)]
    for c in range(-4,5):
        l=(p+wanted(p,d,c))%2
        if physical is not None:
            P=physical[wanted(p,d,c)]
            split=[0]+[P.index(a)+1 for a,b,q in marked(s)]+[len(P)]
            for u,v in zip(split,split[1:]):
                X=[9*P[j]+(c if (j+1)%2==0 else -c) for j in range(u,v)]
                A.append((c,(u+1)%2,len(X)%2,X))
        else:
            start,sp=9-c,1
            for a,b,q in marked(s):
                v=9*a+(1-2*q)*c
                A.append((c,sp,sp^q^1,[start] if start==v else [start,v]))
                start,sp=9*b+(2*q-1)*c,q^1
            v=9*endpoint(s,l)+(c if l==0 else -c)
            A.append((c,sp,sp^l^1,[start,v]))
    return A

def walk(A,W):
    ports={}
    for k,(c,sp,length,X) in enumerate(A):
        for v in {X[0],X[-1]}:
            require(v not in ports,"distinct atom boundary labels")
            ports[v]=k
    colors={};phase=defaultdict(set);P=[];seen=set();pos=1;prev=None
    j=0
    while j<len(W):
        v=W[j];k=ports[v]
        require(k not in seen,"each atom occurs once")
        seen.add(k)
        c,sp,l,X=A[k]
        if v!=X[0]:X=X[::-1];sp^=1^l
        if prev is not None:require(is_square(prev+v),"square connector")
        j+=1
        if len(X)>1:
            require(j<len(W) and W[j]==X[-1],"intact atom traversal")
            j+=1
        colors[v]=pos
        colors[X[-1]]=pos^(1^l)
        if c is not None:phase[c].add(pos^sp)
        pos^=l;prev=X[-1];P+=X
    require(len(seen)==len(A),"whole atom cover")
    for c in range(-4,5):require(len(phase[c])==1,"uniform shift within offset")
    return P,colors,{c:next(iter(z)) for c,z in phase.items()}

def interface(s,l,W,C):
    require(W[:2]==[1,3] and W[-1]==endpoint(s,l),"output header/endpoint")
    js=[]
    for a,b,q in marked(s):
        i=W.index(a)
        require(i+1<len(W) and W[i+1]==b and C[a]==q,"directed/polarized mark")
        js.append(i)
    require(js==sorted(js),"mark order")

def verify_row(S,T,p,d,W):
    phases=[];colors=[]
    for i in range(2):
        _,C,P=walk(atoms(S,p,d+i),W[i])
        interface(T,(p+d+i)%2,W[i],C)
        colors.append(C);phases.append(P)
    require(phases[0]==phases[1],"matched shift between outputs")
    require(all(colors[0][v]==colors[1][v] for v in range(1,5)),"matched singleton parity")

def verify_pair(S,P):
    n=len(P[0]);require(len(P[1])==n+1,"paired lengths")
    cs=[]
    for W in P:
        m=len(W)
        require(sorted(W)==list(range(1,m+1)),"literal interval coverage")
        require(all(is_square(a+b) for a,b in zip(W,W[1:])),"literal square edges")
        C={v:(j+1)%2 for j,v in enumerate(W)}
        interface(S,m%2,W,C);cs.append(C)
    require(all(cs[0][v]==cs[1][v] for v in range(1,n+1)),"literal shared parity")

def expand(S,T,P,d,W0):
    p=len(P[0])%2
    W=W0 if p==0 else W0[::-1]
    verify_row(S,T,p,d,W)
    R=[walk(atoms(S,p,d+i,P),W[i])[0] for i in range(2)]
    n=9*len(P[0])+d
    require(list(map(len,R))==[n,n+1],"lift lengths")
    verify_pair(T,R)
    return R

def main(path):
    x=json.loads(Path(path).read_text()); states=x["states"];rows=x["rows"]
    for s in states.values(): check_state(s)
    count=0
    for a,d,b,W in rows:
        require(a in states and b in states and 4<=d<=12,"table range")
        verify_row(states[a],states[b],0,d,W)
        verify_row(states[a],states[b],1,16-d,W[::-1])
        count+=2
    for a,P in x["seeds"]:
        verify_pair(states[a],P)
        for u,d,b,W in rows:
            if a!=u:continue
            expand(states[a],states[b],P,d if len(P[0])%2==0 else 16-d,W)
    if "F" in states and x["seeds"] and any(a==b=="F" and d==9 for a,d,b,W in rows):
        P=next(P for a,P in x["seeds"] if a=="F" and len(P[0])%2==0)
        W=next(W for a,d,b,W in rows if a==b=="F" and d==9)
        Q=expand(states["F"],states["F"],P,9,W)
        for a,d,b,W in rows:
            if a=="F":
                expand(states["F"],states[b],Q,16-d,W)
        print(f"actual odd-input replay from {len(Q[0])}/{len(Q[1])}")
    print(f"{len(states)} profiles, {count} paired symbolic transitions, {len(x['seeds'])} actual seed pairs")
    keys=defaultdict(set)
    for a,d,b,W in rows: keys[a].add(d)
    if x.get("reset"):
        require(set(map(int,x["reset"]))==set(range(4,13)),"nine reset branches")
        R={(a,d,b):W for a,d,b,W in rows}
        for digit,L in x["reset"].items():
            require(1<=len(L)<=3 and L[0][1]==int(digit),"bounded and independently chosen first residue")
            s="F"
            for a,d,b in L:
                require(a==s and (a,d,b) in R,"reset chain")
                s=b
            require(s=="F","reset returns F")
        def follow(s,P,L):
            for a,d,b in L:
                require(a==s,"execution state")
                p=len(P[0])%2
                P=expand(states[a],states[b],P,d if p==0 else 16-d,R[a,d,b])
                s=b
            return s,P
        Fseed=next(P for a,P in x["seeds"] if a=="F")
        for L in x["reset"].values():
            follow("F",Fseed,L)
        _,odd=follow("F",Fseed,x["reset"]["9"])
        for L in x["reset"].values():
            follow("F",odd,L)
        print("all nine bounded resets on literal even and odd inputs")
        if x.get("probe_4_10_5"):
            _,P=follow("F",Fseed,x["probe_4_10_5"])
            print(f"4,10,5 also expands literally to {len(P[0])}/{len(P[1])}")
    if x.get("closed"):
        require(all(keys[a]==set(range(4,13)) for a in states),"all nine residues close")
        print("CLOSED under all nine residues and both input parities")

if __name__=="__main__":
    main(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name("certificate.json"))
