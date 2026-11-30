from math import isqrt
from itertools import combinations
def find(N,full=False):
    D=[0]+[set() for _ in range(N)]
    for s in range(2,isqrt(2*N)+1):
        z=s*s
        for a in range(max(1,z-N),(z+1)//2):
            b=z-a
            if b==a: continue
            D[a].add(b); D[b].add(a)
    highs=[v for v in range(1,N+1) if len(D[v])>=4]
    for u,v in combinations(highs,2): # pq,pr
        if u in D[v]:continue
        if len(D[u]&D[v])<2:continue
        for a,b in combinations(D[u]&D[v],2): # p,pqr
            if a in D[b] or min(len(D[a]),len(D[b]))<3:continue
            for c in D[a]-D[b]-D[u]-D[v]-{u,v,a,b}: # p^2
                if len(D[c])<3:continue
                x=(D[c]&D[u])-D[v]-D[a]-D[b]-{u,v,a,b,c}
                y=(D[c]&D[v])-D[u]-D[a]-D[b]-{u,v,a,b,c}
                if not x or not y:continue
                for d in D[b]-D[a]-D[u]-D[v]-D[c]-{u,v,a,b,c}: # qr
                    if len(D[d])<3:continue
                    X=(D[d]&D[u])-D[v]-D[a]-D[b]-D[c]-{u,v,a,b,c,d}
                    Y=(D[d]&D[v])-D[u]-D[a]-D[b]-D[c]-{u,v,a,b,c,d}
                    for e in x-D[d]-{d}:
                        for f in y-D[d]-D[e]-{d,e}:
                            for g in X-D[e]-D[f]-{e,f}:
                                for h in Y-D[e]-D[f]-D[g]-{e,f,g}:
                                    if not full: return u,v,a,b,c,d,e,f,g,h
                                    used={u,v,a,b,c,d,e,f,g,h}
                                    bot=(D[a]&D[g]&D[h])-used-D[u]-D[v]-D[b]-D[c]-D[d]-D[e]-D[f]
                                    top=(D[b]&D[e]&D[f])-used-D[u]-D[v]-D[a]-D[c]-D[d]-D[g]-D[h]
                                    for lo in bot:
                                        for hi in top-D[lo]-{lo}: return u,v,a,b,c,d,e,f,g,h,lo,hi
    return None

V=[(1,1,0),(1,0,1),(1,0,0),(1,1,1),(2,0,0),(0,1,1),
   (2,1,0),(2,0,1),(0,1,0),(0,0,1),(0,0,0),(2,1,1)]
L=(2,1,1)
def linked(i,j):
    return sum(abs(x-y) for x,y in zip(V[i],V[j]))==1
def square(x):
    return isqrt(x)**2==x
def verify(labels):
    assert min(labels)>0 and len(set(labels))==len(labels)
    for i,j in combinations(range(len(labels)),2):
        assert square(labels[i]+labels[j])==linked(i,j),(i,j)
def main():
    cases=[(207,False,None),(208,False,(3,48,1,33,168,192,193,121,97,208)),
           (896,True,None),(897,True,(1,97,24,3,337,481,624,192,360,744,40,897))]
    for n,full,expected in cases:
        result=find(n,full)
        assert (result is None)==(expected is None)
        if expected: verify(expected); verify(result)
        print(n,'full' if full else 'proper',result)
    c=425
    legs=((297,304),(255,340),(200,375))
    D=[b*b-a*a for a,b in legs]
    assert all(a*a+b*b==c*c for a,b in legs)
    labels=[c*c+(-1)**sum(v)*sum((2*x-d)*e for x,d,e in zip(v,L,D)) for v in V]
    verify(labels)
    for i,v in enumerate(V):
        j=V.index(tuple(d-x for d,x in zip(L,v)))
        assert labels[i]+labels[j]==2*c*c
    print('complement-preserving labels in divisor order:',labels)
    cycle=[10,2,0,3,11,6,4,7,1,9,5,8]
    assert sorted(cycle)==list(range(12))
    assert all(linked(a,b) for a,b in zip(cycle,cycle[1:]+cycle[:1]))
    for N in (25,32):
        D={x:{y for y in range(1,N+1) if y!=x and square(x+y)} for x in range(1,N+1)}
        assert max(len(D[x]&D[y]) for x,y in combinations(D,2))==1
    print('Hamilton cycle, parity repair and Q25/Q32 common-neighbor check passed.')
if __name__=='__main__':
    main()
