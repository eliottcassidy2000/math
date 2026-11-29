"""Elementary replay: the two divisor actions and the two Monster graphs."""
from ast import literal_eval, parse, Assign, Name
from collections import Counter, deque
from itertools import combinations, permutations, product
from pathlib import Path
from runpy import run_path
from math import gcd

def divisor_graph():
    coords=list(product(range(3),range(2),range(2)))[1:-1]
    top=(2,1,1)
    dist=lambda a,b:sum(abs(x-y) for x,y in zip(a,b))
    rev=lambda a:tuple(x-y for x,y in zip(top,a))
    orbit=lambda a:min(a,rev(a))
    edges=[(a,b) for a,b in combinations(coords,2) if dist(a,b)==1]
    deg=Counter(x for e in edges for x in e)
    assert Counter(map(sum,coords))=={1:3,2:4,3:3}
    assert Counter(deg.values())=={2:4,3:4,4:2}
    Q=Counter(tuple(sorted((orbit(a),orbit(b)))) for a,b in edges)
    assert len(Q)==6 and Counter(Q.values())=={2:5,4:1}
    assert all(sum(a)%2!=sum(b)%2 for a,b in Q)
    assert len(set(permutations("ppqr")))==12 and len(set(permutations(("p1","p2","q","r"))))==24

    # The rotation inherited from duck_primes_20260925.md, at N=60.
    D={2**a*3**b*5**c for a,b,c in coords}
    C={x:60//x for x in D}
    R={2:3,3:5,5:2,6:15,15:10,10:6,4:12,12:20,20:4,30:30}
    U={x:R[C[x]] for x in D}
    def cycle(a,x):
        r=[x];y=a[x]
        while y!=x:r.append(y);y=a[y]
        return tuple(r)
    orbs={frozenset(cycle(U,x)) for x in D}
    assert sorted(map(len,orbs))==[1,2,7]
    tr=next(e for e in orbs if len(e)==2)
    def closure(A, action):
        A=set(A);todo=list(A)
        for x in todo:
            for op in (R,C):
                y=action(op,x)
                if y not in A:A.add(y);todo.append(y)
        return A
    assert closure([2],lambda op,x:op[x])==D
    orbit_tr=closure([tr],lambda op,e:frozenset(op[x] for x in e))
    assert len(orbit_tr)==45 # all transpositions occur by conjugating U^7
    print('p^2qr rank and degree histograms:',Counter(map(sum,coords)),Counter(deg.values()))
    print('quotient edge multiplicities:',Counter(Q.values()))
    print('complement/label product cycles:',[cycle(U,min(o)) for o in sorted(orbs,key=len)])
    print('generated transposition orbit:',len(orbit_tr))

def atlas():
    path=Path(__file__).resolve().parent.parent/'monster_105_anchor_boundary_20261129'/'atlas_and_arithmetic.py'
    tree=parse(path.read_text())
    node=next(n for n in tree.body if isinstance(n,Assign)
              and any(isinstance(j,Name) and j.id=='P' for j in n.targets))
    P=literal_eval(node.value)
    order=lambda a:int(a[:-1])
    def edge(a,b):
        return bool(gcd(order(a),order(b))==1 and
                    {x for x in set(P[a].split())&set(P[b].split())
                     if order(x)==order(a)*order(b)})
    quad=('4A','2A','13A','3C')
    N={x:tuple(edge(x,y) for y in quad) for x in P if x not in quad}
    bits=(True,True,False,False)
    assert {x for x,v in N.items() if v==bits}=={'3B','5A','11A'}
    assert {x for x,v in N.items() if v==bits and order(x) not in (2,3,4,13)}=={'5A','11A'}
    assert N['7A']==(True,True,False,True) and N['5B']==N['7A']
    assert {x for x in N if edge('4A',x) and edge(x,'13A')}=={'3A'}  # 3C is in quad
    through={x for x in P if edge('11A',x) and edge(x,'13A') and not edge(x,'4A')}
    assert through=={'2A'}
    print('ATLAS pentagon completions, before distinct-order guard:',[x for x,v in N.items() if v==bits])
    print('11A induced three-edge path endings:',through)

def valuation():
    bases={2,3,4,5,7,11,13}
    def graph(a):
        return {4:a//2,2:a,5:3,3:7,7:4,13:2,11:1}
    def cycles(f):
        out=set()
        for x in f:
            w=[];y=x
            while y in f and y not in w:
                w.append(y);y=f[y]
            if y in w:out.add(frozenset(w[w.index(y):]))
        return out
    assert cycles(graph(4))=={frozenset({2,4})}
    assert cycles(graph(5))=={frozenset({4,2,5,3,7})}
    assert [a for a in range(28) if any(len(c)==5 for c in cycles(graph(a)))]==[5]
    assert 4+7+3+4+1+2+4==25 and (25-1,25+1)==(24,26)

def nine_degrees():
    path=Path(__file__).resolve().parent.parent/'metagraph_directed_triads_20261129'/'small_census.py'
    nodes,arrows,_=run_path(str(path))['census'](5)
    assert nodes[4]==(9,9,1) and nodes[5]==(9,9,3)
    X=[]
    for i in (4,5):
        indeg=[sum(w for (a,b),w in g.items() if b==i) for g in arrows]
        outdeg=[sum(w for (a,b),w in g.items() if a==i) for g in arrows]
        X.append(tuple(indeg+outdeg))
    assert X==[(1,2,0,2),(1,2,2,1)]
    print('two 9s (blue in, black in, blue out, black out):',X)

if __name__=='__main__':
    divisor_graph()
    atlas()
    valuation()
    nine_degrees()
