from itertools import combinations, permutations
from collections import Counter
from math import isqrt

def degree_one_host(B,O):
    x=1+max(max(e) for e in B);y=x+1
    A=set(B)
    A|={(z,x) for z in range(x)}
    A.add((x,y))
    A|={(y,z) if z in O else (z,y) for z in range(x)}
    return A

def ham(A,n):
    return sum(all((a,b) in A for a,b in zip(p,p[1:])) for p in permutations(range(n)))

def cut_params(B):
    V=set(range(4))
    paths=Counter((p[0],p[-1]) for p in permutations(V)
                  if all((a,b) in B for a,b in zip(p,p[1:])))
    def tri(U):
        a,b,c=sorted(U)
        return all(z in B for z in [(a,b),(b,c),(c,a)]) or all(z in B for z in [(b,a),(c,b),(a,c)])
    t=sum(tri(U) for U in combinations(V,3))
    w=[1+sum((o,a) in B and (a,b) in B for a,b in permutations(V-{o},2))+2*tri(V-{o}) for o in range(4)]
    W={(u,v):int((u,v) in B)+paths[u,v] for u,v in permutations(V,2)}
    return t,w,W

def square_paths(n):
    E=[[] for i in range(n+1)]
    for a,b in combinations(range(1,n+1),2):
        if isqrt(a+b)**2==a+b:E[a].append(b);E[b].append(a)
    leaves=[v for v in range(1,n+1) if len(E[v])==1]
    assert leaves
    s=leaves[0];result=[]
    def rec(v,M):
        if M.bit_count()==n:result.append(v);return
        for w in E[v]:
            if not M>>w&1:rec(w,M|1<<w)
    rec(s,1<<s)
    return s,sorted(result)

def main():
    rows=[]
    for flip in ([],[(0,2)],[(1,3)],[(0,3)]):
        B={(b,a) if (a,b) in flip else (a,b) for a,b in combinations(range(4),2)}
        t,w,W=cut_params(B)
        Q=[]
        for m in range(1,16):
            O={i for i in range(4) if m>>i&1}
            q=t+sum(w[i] for i in O)+sum(W[i,j] for i in O for j in range(4) if j not in O)
            assert 2*q+1==ham(degree_one_host(B,O),6)
            assert q!=10
            Q.append(q)
        rows.append((w,sorted(set(Q))))
    print('Four four-site contact boards:',rows)
    for n,end in [(15,(8,[9])),(16,(8,[16])),(17,(16,[17])),
                  (23,(18,[2,9,22])),(25,(18,[2,3,4,8,9,10,11,13,22,23]))]:
        assert square_paths(n)==end
    print('Square-sum leaf-root endpoint inventories at 15,16,17,23,25 passed.')
if __name__=='__main__':main()
