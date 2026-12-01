from collections import deque
from itertools import combinations


def dist(n,E,u,v):
    A=[set() for _ in range(n)]
    for a,b in E: A[a].add(b);A[b].add(a)
    d={u:0}
    Q=deque([u])
    while Q:
        a=Q.popleft()
        for b in A[a]:
            if b not in d:
                d[b]=d[a]+1;Q.append(b)
    return d[v]


def example():
    B={tuple(sorted((i,(i+1)%8))) for i in range(8)}
    n=8
    M=set()
    slots=[]
    for a,b,p,q in [(0,1,1,2),(1,3,1,1),(0,3,1,2)]:
        u,v=a,b
        for _ in range(p):
            B.add(tuple(sorted((u,n))));u=n;n+=1
        for _ in range(q):
            B.add(tuple(sorted((v,n))));v=n;n+=1
        M.add(tuple(sorted((u,v))))
        slots.append((a,b))
    G=B|M
    assert not any(all((u,v) in G for u,v in combinations(t,2)) for t in combinations(range(n),3))
    assert all(dist(n,B,u,v)%2==0 for u,v in M)
    assert max(sum((m>>u&1)!=(m>>v&1) for u,v in G) for m in range(1<<(n-1)))==len(B)
    assert sorted(dist(n,B,u,v) for u,v in M)==[4,4,6]
    assert sum((1+dist(n,B,u,v))**2 for u,v in M)==99
    assert slots==[(0,1),(1,3),(0,3)]
    print('16-vertex rank-four example: three defects, shortest odd detours 5,5,7, Gamma=99')


def numerics():
    # Formula used for the c>=2 cactus case; D <= n-1-c.
    for n in range(7,101):
        for c in range(2,(n-1)//3+1):
            E=n-1+c; D=n-1-c
            assert E*(D+1)**2==(n*n-(c-1)**2)*D+E
            if c==2 and n>7: assert E*(D+1)**2 < (n*n+1)*D
            if c>=3: assert E*(D+1)**2 <= n*n*D
    # For each m the worst (ell+1)^2/ell occurs at 1 or m/2.
    for m in range(6,201,2):
        assert all((ell+1)**2<=m*ell for ell in range(1,m//2+1))


if __name__=='__main__':
    numerics()
    example()
