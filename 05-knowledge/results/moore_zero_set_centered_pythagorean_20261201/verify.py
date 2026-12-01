from itertools import combinations,product
from random import Random


def graph(V,p):
    return [{j for j,y in enumerate(V) if j!=i and p(x,y)} for i,x in enumerate(V)]


def matrix_checks(G,d):
    n=len(G)
    assert n==d*d+1 and all(len(x)==d for x in G)
    q=[(u,v,len(G[u]&G[v]),int(v in G[u])) for u,v in combinations(range(n),2)]
    numerator_t=sum(a*c for u,v,c,a in q)
    numerator_s=sum(c*(c-1) for u,v,c,a in q)
    assert numerator_t%3==0 and numerator_s%4==0
    T,C=numerator_t//3,numerator_s//4
    F=2*sum((a+c-1)**2 for u,v,c,a in q)
    assert F==12*T+8*C
    S={z for u,v,c,a in q if a+c>1 for z in (u,v)}
    assert S=={z for u,v,c,a in q if a+c!=1 for z in (u,v)}
    if S:
        f=lambda u,v: 0 if u==v else len(G[u]&G[v])+(v in G[u])-1
        for v in S:
            pos={u for u in S if f(u,v)>0}
            neg={u for u in S if f(u,v)<0}
            for x in pos:
                ext=G[x]-S
                assert ext<=set.union(*(G[y] for y in neg))
                assert all(len(ext&G[y])<=1 for y in neg)
        assert 6*T+4*C>=d+1
    return F


def main():
    for r in range(1,12):
        n=2*r+1
        A=graph(list(range(n)),lambda x,y:(y-x)%n in (1,n-1))
        for x in range(n):
            visits=[x]+[(x+j)%n for j in range(1,r+1)]+[(x-j)%n for j in range(1,r+1)]
            assert len(set(visits))==n
    P=graph(list(combinations(range(5),2)),lambda x,y:not set(x)&set(y))
    assert matrix_checks(P,3)==0
    H=graph(list(product(range(2),range(5),range(5))),
            lambda x,y: (x[1]==y[1] and (y[2]-x[2])%5 in (x[0]+1,4-x[0]))
                        if x[0]==y[0] else
                        ((y[2]-x[2] if x[0]==0 else x[2]-y[2])-x[1]*y[1])%5==0)
    assert matrix_checks(H,7)==0
    for d in range(2,15):
        n=d*d+1
        G=graph(list(range(n)),lambda x,y:min((y-x)%n,(x-y)%n)<=d//2 or (d%2 and (y-x)%n==n//2))
        if d<8:matrix_checks(G,d)
    for d,t,X,Y in [(3,3,4,5),(7,5,12,13),(57,15,112,113)]:
        assert t*t==4*d-3 and X==2*d-2 and Y==2*d-1 and t*t+X*X==Y*Y
        assert (d*(d-2))**2-t*t==(d-3)*(d-1)*(d*d+1)
    print('Odd-cycle radius ladder, Moore energy, three Seidel triples and local defect coverage verified.')


if __name__=='__main__':main()
