#!/usr/bin/env python3
"""Exact checks for the 56-slot Moore holonomy reduction; Python standard library.
Generators: GAP PrimGrp, data/gps1.g, commit 4ce779157c2a89b2ef513caf1efb2afb905baf2b.
Run with --quick to omit ternary rank replays.
"""
from itertools import combinations, product
from collections import Counter
import re, sys
GEN = [['(1,18)(2,19)(3,53)(5,48)(6,30)(7,27)(8,33)(10,15)(11,28)(12,21)(13,32)(16,40)(17,29)(22,34)(23,44)(24,46)(26,37)(31,54)(35,45)(36,49)(39,41)(43,52)(47,50)(51,55)', '(2,3,38,28)(4,42,34,16)(5,13,21,25)(6,9,51,45)(7,55,40,12)(8,52,46,19)(10,22,30,18)(11,17,37,32)(14,15,23,48)(20,54)(26,31,49,35)(29,47)(33,39,56,53)(36,50,41,44)'], ['(1,2)(4,6)(7,10)(8,12)(9,13)(14,19)(15,21)(16,22)(17,24)(18,25)(20,28)(23,31)(27,34)(29,37)(33,40)(39,45)(41,48)(42,50)(43,51)(44,53)(49,55)', '(1,33,23,3)(2,42,52,27)(4,48,50,29)(5,35,37,19)(6,20,39,40)(7,47)(8,22,32,44)(9,14)(10,34,56,18)(11,12,41,24)(13,31,53,38)(15,54)(16,55)(17,43,26,45)(21,25,36,51)(28,46,30,49)'], ['(1,4)(2,35)(3,24)(5,36)(6,20)(7,13)(8,53)(9,25)(10,55)(11,15)(12,42)(14,22)(16,27)(17,38)(19,46)(21,29)(23,45)(26,51)(28,52)(30,34)(31,56)(33,44)(37,41)(39,43)(47,48)', '(1,49)(2,40,56,17)(3,24,48,52)(4,42,21,10)(6,25,39,28)(7,37)(8,47,38,34)(11,14,55,41)(12,35,27,13)(15,44,18,45)(16,23,54,46)(19,33,26,36)(20,29,53,50)(22,43,31,32)'], ['(1,37)(2,50)(3,52)(4,5)(6,33)(7,44)(8,11)(9,19)(10,31)(12,45)(13,30)(14,36)(15,51)(16,32)(17,25)(18,35)(20,34)(21,26)(22,41)(23,42)(24,56)(27,49)(28,55)(29,53)(38,43)(39,46)(40,54)(47,48)', '(1,40,51,9,30,27)(2,39,35,10,7,26)(3,21,46,23,33,29)(4,15,25,34,36,32)(5,41,12,22,17,14)(6,38,24,43,53,45)(8,44,55,47,18,11)(13,50,37,48,56,28)(16,54,52,42,19,20)(31,49)'], ['(1,2)(4,6)(7,10)(8,12)(9,13)(14,19)(15,21)(16,22)(17,24)(18,25)(20,28)(23,31)(27,34)(29,37)(33,40)(39,45)(41,48)(42,50)(43,51)(44,53)(49,55)', '(1,3,5,8,10,15)(2,4,7,11,16,23)(6,9,14,20,29,38)(12,17,22,30,21,25)(13,18,26,33,41,49)(19,27,35,43,52,31)(24,32,39,46,50,55)(28,36,44,53,56,48)(34,42)(37,45,51,40,47,54)']]
N = 56
I = bytes(range(N))
TAIL = bytes(range(N,256))
MASK = (1 << (N*N))-1
def perm(s):
    p=list(I)
    for k in re.findall(r'\(([^()]*)\)',s):
        a=[int(x)-1 for x in k.split(',')]
        for i,j in zip(a,a[1:]+a[:1]):
            p[i]=j
    return bytes(p)
def inv(g):
    h=bytearray(N)
    for i,a in enumerate(g): h[a]=i
    return bytes(h)
def group(gs):
    ts=[g+TAIL for g in gs]
    out=[I]; visited={I}
    for g in out:
        for h in ts:
            x=g.translate(h)
            if x not in visited:
                visited.add(x);out.append(x)
    return out
def der(g):return all(i!=x for i,x in enumerate(g))
def col(g):return sum(1<<(N*i+x) for i,x in enumerate(g))
def add(a,b,c,d):
    x=MASK^(a|b);y=MASK^(c|d)
    return (a&y)|(c&x)|(b&d), (b&y)|(d&x)|(a&c)
def f3(vectors,target):
    E=[None]*(N*N); rank=0
    for a in vectors:
        b=0
        while a or b:
            k=(a|b).bit_length()-1
            if b>>k&1:a,b=b,a
            if E[k] is None:E[k]=(a,b);rank+=1;break
            c,d=E[k];a,b=add(a,b,d,c)
    a,b=target,0
    while a or b:
        k=(a|b).bit_length()-1
        if E[k] is None: break
        if b>>k&1:a,b=b,a
        c,d=E[k];a,b=add(a,b,d,c)
    return rank, not (a or b)
def orbital(G):
    H=[g for g in G if g[0]==0]
    O=next({g[i] for g in H} for i in range(1,N) if len({g[i] for g in H})==10)
    return [sum(1<<v for v in {g[i] for g in G if g[0]==u for i in O}) for u in range(N)]
def iso(A,B):
    n=len(A)
    def solve(dom,mp,un):
        if not un:return mp
        x=min(un,key=lambda x:(dom[x].bit_count(),x));ds=dom[x];uv=un-{x}
        while ds:
            q=ds&-ds;y=q.bit_length()-1;ds^=q;nd=dom[:]
            for u in uv:
                nd[u]&=~q&(B[y] if A[x]>>u&1 else ~B[y])
                if not nd[u]:break
            else:
                r=solve(nd,mp+[(x,y)],uv)
                if r is not None:return r
        return None
    return dict(solve([(1<<n)-1]*n,[],set(range(n))))
def gtype(G,gs,A4,gs4):
    # A4 is the orbital adjacency for PrimGrp(56,4), not an alternating group.
    A=orbital(G); m=iso(A4,A)
    pos=bytes(m[i] for i in range(N))
    conjug=[g0 for g in gs4 for g0 in [bytes(pos[g[i]] for i in inv(pos))]]
    gset=set(G)
    assert all(g in gset for g in conjug)
    fmul=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]
    pts=[x for x in product(range(4),repeat=3) if next((u for u in x if u),0)==1]
    lines=[sum(1<<i for i,x in enumerate(pts)
               if not (fmul[x[0]][a[0]]^fmul[x[1]][a[1]]^fmul[x[2]][a[2]]))
           for a in pts]
    ov=[sum(1<<i for i in ids) for ids in combinations(range(21),6)]
    ov=[x for x in ov if all((x&a).bit_count() in (0,2) for a in lines)]
    assert len(ov)==168
    C=[ov[0]];seen=set(C)
    for x in C:
        for y in ov:
            if not x&y and y not in seen:C.append(y);seen.add(y)
    assert len(C)==56
    src=[sum(1<<j for j,y in enumerate(C) if not x&y) for x in C]
    mp=iso(src,A);C=[C[i] for i in inv(bytes(mp[i] for i in range(N)))]
    P=[bytes(j for j,x in enumerate(C) if x>>i&1) for i in range(21)]
    L=[bytes(j for j,x in enumerate(C) if not x&a) for a in lines]
    mk=P+L; lookup={x:i for i,x in enumerate(mk)}
    assert len(lookup)==42 and set(map(len,mk))=={16}
    assert all(len(set(x)&set(y))==4 for bank in [P,L] for x,y in combinations(bank,2))
    assert all(len(set(P[i])&set(L[j]))==(0 if lines[j]>>i&1 else 6)
               for i in range(21) for j in range(21))
    def act(g,x):return lookup[bytes(sorted(x.translate(g+TAIL)))]
    for g in gs+conjug:
        b=[act(g,x) for x in mk]
        assert all((y>=21) == ((i>=21) ^ (b[0]>=21)) for i,y in enumerate(b))
    assert all(act(g,P[0])>=21 for g in G if der(g) and g.translate(g+TAIL)==I)
    hist=Counter()
    def order(p):
        from math import lcm
        return lcm(*map(len,orbitparts(p)))
    for g in G:
        if der(g) and act(g,P[0])<21:
            hist[order(g),sum(act(g,mk[i])==i for i in range(21)),sum(act(g,mk[i])==i for i in range(21,42))]+=1
    assert hist=={(7,0,0):5760,(14,0,0):5760,(4,1,1):2520,(8,1,1):5040}
    print("preserving derangements by order, point fixes and line fixes:",sorted(hist.items()),flush=True)
    Z=[]
    for g in G:
        if act(g,P[0])>=21:continue
        Z.append(bytes(act(g,x) for x in P))
    assert len(Z)==40320 and len(set(Z))==40320
    fixed=lambda g:sum(i==x for i,x in enumerate(g))
    assert max(fixed(g) for g in Z if g!=bytes(range(21)))==7
    sev=[g for g in Z if fixed(g)==7]
    assert len(sev)==120 and max(sum(a==b for a,b in zip(g,h)) for g,h in combinations(sev,2))==5
    parity=lambda g:sum(x>y for i,x in enumerate(g) for y in g[i+1:])%2
    assert len(set((parity(g),int(act(g,P[0])>=21)) for g in G))==4
    assert all(parity(g)==0 for g in conjug) and any(act(g,P[0])>=21 for g in conjug)
    for g in G:
        if act(g,P[0])>=21 or not der(g):continue
        if g.translate(g+TAIL).translate(g+TAIL).translate(g+TAIL).translate(g+TAIL).translate(g+TAIL).translate(g+TAIL)!=I:continue
        f=bytes(act(g,x) for x in P)
        OO=orbitparts(f)
        if len(OO)==3 and list(map(len,OO))==[7]*3:
            assert all(Counter((sum(1<<x for x in z)&a).bit_count() for a in lines)=={1:14,3:7} for z in OO)
            break
    else:raise AssertionError("Baer subplane partition not found")
    print("Gewirtz geometry checked: 21+21 marks, 120 seven-fix maps, agreement <=5", flush=True)
def orbitparts(g):
    left=set(range(len(g))); parts=[]
    while left:
        j=min(left); part=[]
        while j in left:
            left.remove(j);part.append(j);j=g[j]
        parts.append(sorted(part))
    return parts
def seven_packets(G,D,expected):
    h=next(g for g in D if list(map(len,orbitparts(g)))==[7]*8)
    O=orbitparts(h)
    first=sum(1<<(56*i+x) for i,oi in enumerate(O) for x in oi)
    cover=((1<<448)-1)^first
    packets={sum(1<<(56*i+g[x]) for i,oi in enumerate(O) for x in oi) for g in G}
    assert len(packets)==len(G)//7
    M=sorted(b for b in packets if b&first==0)
    assert len(M)==expected
    R={j:[b for b in M if b>>j&1] for j in range(448) if cover>>j&1}
    states=set()
    def solve(todo):
        if not todo:return True
        if todo in states:return False
        states.add(todo);rem=todo;best=None
        while rem:
            b=rem&-rem;j=b.bit_length()-1;rem^=b
            cand=[p for p in R[j] if p&todo==p]
            if not cand:return False
            if best is None or len(cand)<len(best):best=cand
        return any(solve(todo^p) for p in best)
    assert not solve(cover)
    A=[g for g in D if g.translate(g+TAIL)==I]
    assert len(A)==280
    assert min(sum(g[x]!=i for i,x in enumerate(g)) for g in D if g.translate(g+TAIL)!=I)==48
    a=A[0]
    assert all(not (der(g.translate(a+TAIL)) and g.translate(a+TAIL)==a.translate(g+TAIL))
               for g in A)
    assert not any(len(c)==14 and set(map(len,c))=={4} for c in map(orbitparts,D))
    # Check the fixed-point-free involutions are a single conjugacy class.
    assert len({inv(g).translate(a+TAIL).translate(g+TAIL) for g in G})==280
    print("7-packets:",len(G)//7,expected,"compatible,",len(states),"failed states;",
          "no regular C4 or V4",flush=True)
def hoffman_singleton():
    A=[set() for _ in range(50)]
    def e(x,y):A[x].add(y);A[y].add(x)
    for i,j in product(range(5),repeat=2):
        e(5*i+j,5*i+(j+1)%5);e(25+5*i+j,25+5*i+(j+2)%5)
        for k in range(5):e(5*i+j,25+5*k+(j+i*k)%5)
    assert all(len(x)==7 for x in A)
    assert all(len(A[i]&A[j])==(j not in A[i]) for i,j in combinations(range(50),2))
    I6=tuple(range(6))
    def compose(p,q):return tuple(p[x] for x in q)
    for root in range(50):
        b=sorted(A[root]);D=[sorted(A[j]-{root}) for j in b]
        def raw(i,j):return tuple(next(k for k,z in enumerate(D[j]) if z in A[x]) for x in D[i])
        gauges=[I6]+[raw(0,j) for j in range(1,7)]
        def T(i,j):
            p=raw(i,j);return tuple(gauges[j].index(p[x]) for x in gauges[i])
        for i,j,k in combinations(range(7),3):
            w=compose(T(k,i),compose(T(j,k),T(i,j)))
            assert [len(c) for c in orbitparts(w)]==[2,2,2]
        gs=[T(i,j) for i,j in combinations(range(1,7),2)]
        Q=[I6];seen={I6}
        for g in Q:
            for h in gs:
                u=compose(g,h)
                if u not in seen:Q.append(u);seen.add(u)
        assert len(Q)==720
    print("Hoffman-Singleton: 50 roots, 35 involutory returns each, S6")
def cycles():
    lim=63; q=55
    nums=[0]*(lim+1)
    for eig,m in [(56,1),(-1,56),(7,1672),(-8,1463)]:
        a,b=2,eig;nums[1]+=m*b
        for j in range(2,lim+1):a,b=b,eig*b-q*a;nums[j]+=m*b
    for j in range(2,lim+1,2):nums[j]+=2*86184
    prim=[0]*(lim+1)
    for j in range(1,lim+1):
        residual=nums[j]-sum(2*k*prim[k] for k in range(1,j) if j%k==0)
        assert residual>=0 and residual%(2*j)==0
        prim[j]=residual//(2*j)
    assert prim[1:8]==[0,0,0,0,53089344,2389839760,108643550400]
    print("primitive leaf-circuit counts at 7 / 21 / 63:",*[prim[j] for j in (7,21,63)])
def main():
    hoffman_singleton();cycles()
    Gs=[list(map(perm,gg)) for gg in GEN]; A4=None
    expected=[(20160,8280,1594,1538,False),(40320,19080,1595,1539,False),
              (40320,17520,1595,1539,False),(40320,20880,1595,1539,True),
              (80640,40920,1596,1540,True)]
    for i,gs in enumerate(Gs,1):
        G=group(gs);D=[g for g in G if der(g)]
        o,d,allr,dr,included=expected[i-1]
        assert len(G)==o and len(D)==d
        if '--quick' not in sys.argv:
            a=f3(map(col,G),MASK);b=f3(map(col,D),MASK^col(I))
            assert a==(allr,included) and b==(dr,included)
            print(i,len(G),len(D),a,b,flush=True)
        if i==4:A4=orbital(G);seven_packets(G,D,73)
        if i==5:seven_packets(G,D,201);gtype(G,gs,A4,Gs[3])
if __name__=='__main__':main()
