from itertools import combinations

def board(p):
    a = next((x for x in range(1,p) if 243*x*x%p==1), None)
    if a is None: return
    q = {x*x%p for x in range(1,p)}
    u,v = [0]*p,[0]*p
    for x in range(p):
        u[(x**3-x)%p] += 1
        v[(x**3-12*x)%p] += 1
    B = []
    for t in range(p):
        A,D=(1-243*t*t)%p,(1-27*t*t)%p
        B.append(None if not(A and D) else
                 2*(u[6*t%p]-1)+(1 if A in q else -1)*(v[(20-972*t*t)%p]-1))
    return a,q,B

def graph(p,a,q,H):
    chi=lambda x: 1 if x%p in q else -1
    G={}
    for h in H:
        for d,label in ((a,chi(-243)),(3*a,chi(-243)*chi(-3))):
            x,y=(h-d)%p,(h+d)%p
            G.setdefault(x,[]).append((y,label))
            G.setdefault(y,[]).append((x,label))
    seen={}; c=0; ok=True
    for v in G:
        if v in seen: continue
        seen[v]=1; c+=1; todo=[v]
        while todo:
            x=todo.pop()
            for y,s in G[x]:
                if y in seen:
                    ok &= seen[y]==s*seen[x]
                else:
                    seen[y]=s*seen[x]; todo.append(y)
    return len(G)-c,ok

def count(p,B,H):
    ans=[0,0]
    for t in range(p):
        w=[B[(t-h)%p] for h in H]
        ans[0]+=all(x==6 for x in w)
        ans[1]+=all(x==-3 for x in w)
    return ans

rejected=0
for p in (11,13,23,37,47,61,71,73,83,97):
    z=board(p)
    if z is None: continue
    a,q,B=z
    for offsets in combinations(range(1,p),2):
        H=(0,)+offsets
        if not graph(p,a,q,H)[1]:
            rejected+=1
            assert not any(all(B[(t-h)%p] in (6,-3) for h in H) for t in range(p))
assert rejected>0
print("incompatible three-offset graphs checked:",rejected)

expected={1009: ([0,2],[0,0]),1019: ([0,0],[0,0]),10007: ([0,0],[0,15]),
          10009: ([2,18],[0,12]),65521: ([6,200],[1,104])}
for p,row in expected.items():
    a,q,B=board(p)
    for I,r,want in zip(((0,1,2),(0,1,3)),(5,6),row):
        H=[2*a*i%p for i in I]
        assert graph(p,a,q,H)[0]==r
        assert count(p,B,H)==want
    print(p,row)
