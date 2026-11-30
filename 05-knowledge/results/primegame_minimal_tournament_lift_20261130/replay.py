from itertools import combinations, product, permutations

F=[(17,91),(78,85),(19,51),(23,38),(29,33),(77,29),(95,23),
   (77,19),(1,17),(11,13),(13,11),(15,2),(1,7),(55,1)]
P=(2,3,5,7,11,13,17,19,23,29)
U=P[4:]
def exps(n,ps):
    a=[]
    for p in ps:
        k=0
        while n%p==0: n//=p;k+=1
        a.append(k)
    assert n==1
    return a
def bare(n):
    a=h=0
    while n%2==0: n//=2;a+=1
    while n%7==0: n//=7;h+=1
    return (a,h) if n==1 else None
def main():
    A=[]
    for a,b in F:
        aa,bb=exps(a,P),exps(b,P)
        sr=[p for p,k in zip(U,bb[4:]) for _ in range(k)]
        tr=[p for p,k in zip(U,aa[4:]) for _ in range(k)]
        assert len(sr)<=1 and len(tr)<=1
        A.append((sr[0] if sr else None,tr[0] if tr else None,
                  tuple(x-y for x,y in zip(aa[:4],bb[:4]))))
    E={(u,v) for u,v,_ in A if u is not None and v is not None}
    R=[(u,v) for u,v in combinations(U,2) if (u,v) in E and (v,u) in E]
    assert R==[(11,13),(11,29),(13,17),(19,23)]
    cv=next(S for k in range(len(U)+1) for S in combinations(U,k)
            if all(u in S or v in S for u,v in R))
    assert len(cv)==3
    T={(u,v):delta for u,v,delta in A if u is not None and v is not None}
    ret=[]
    for u,v in R:
        ret.append(tuple(x+y for x,y in zip(T[u,v],T[v,u])))
    assert ret==[(0,0,0,0),(0,-1,0,1),(1,1,-1,-1),(-1,0,1,0)]
    assert tuple(map(sum,zip(*ret)))==(0,0,0,0)
    lift=set()
    for u,v in E:
        for i in (0,1):
            j=i^(int((v,u) in E and u>v))
            lift.add(((u,i),(v,j)))
    assert not any((y,x) in lift for x,y in lift)
    for u,v in R:
        for i in (0,1):
            assert ((u,i),(v,i)) in lift and ((v,i),(u,1-i)) in lift
    for u,v in E:
        assert all(sum(x==(u,i) and y[0]==v for x,y in lift)==1 for i in (0,1))
    for u,v in R:
        K={(u,0),(u,1),(v,0),(v,1)}
        cross={(x,y) for x,y in lift if x in K and y in K}
        for a,b in product((0,1),repeat=2):
            E4=cross|{((u,a),(u,1-a)),((v,b),(v,1-b))}
            assert sum(all((x,y) in E4 for x,y in zip(w,w[1:])) for w in permutations(K))==5
    N=1;n=2;steps=0;hits=[]
    while N<60:
        for i,(a,b) in enumerate(F,1):
            if n%b==0:
                n=n//b*a;break
        steps+=1
        if i!=9: continue
        N+=1
        d=max(k for k in range(1,N) if N%k==0)
        assert bare(n)==(N,d-1)
        if d==1:hits.append(N)
    print('Reciprocal pairs:',R,'edge-cover clones:',cv,'persistent sites:',2*len(U))
    print('Data returns:',ret)
    print('Integer interpreter to candidate',N,'in',steps,'steps; prime checkpoints:',hits)
if __name__=='__main__':
    main()
