"""Check the lifted vertex formula against the endpoint graph in both phases."""
from check_insert import *
from diamond import cut, trim, pad, edges

def schedule(w, gap):
    r = w.count('2')
    b = r+w.count('1')
    Z = w.count('0')
    i = len(w)-gap
    w = w[::-1]
    # New 2 rightmost among equal A.
    while i < len(w) and w[i]=='2':
        i+=1
    s = w[:i].count('2')
    a0 = w[:i].count('0')
    oR = w[i:].count('1')
    j = s+a0+1
    P = [p for p,x in enumerate(w.replace('1',''),1) if x=='2' and p>=j]+list(range(r+Z+1,b+Z+1))
    seq = []
    for x in ('0','1'):
        for h in reversed([k for k,y in enumerate(w) if y==x]):
            k = w[:h].count('2')+(w[:h].count('0') if x=='0' else 0)
            seq.append((j, tuple(P), h>=i, x,k))
            if h>=i and any(p>k for p in P):
                P.remove(min(p for p in P if p>k))
            if x=='0':
                j-=int(h<i)
                P=[p-(p>k) for p in P]
    t = b-len(P)+a0-oR
    for j0,P0,right,x,k in seq:
        yield (j0,P0,t),(x,k,k+right)
        if x=='0' and not right:t-=1
        if x=='1' and right:t+=1
    yield (j,tuple(P),t),None

def image(w,j,P,t):
    w=pad(w,max([j-1,t+len(P)]+list(P)))
    assert all(max(w[j-1:p])==w[p-1] for p in P)
    R = [p for i,p in enumerate(P,1) if w[p-1]<=t+i]
    a=t+len(R)+1
    assert max(w[:j-1],default=0)<a
    u=[x+(x>=a) for x in w]
    u.insert(j-1,None)
    for y,x in zip([j-1]+R,[w[p-1] for p in R]+[a]):
        u[y]=x
    return trim(tuple(u))

@lru_cache(8192)
def succ(w,x,k):
    if x=='1':
        return cut(w,k) if k else (w,)
    if k==0:
        return (trim(tuple(i-1 for i in w[1:])),) if not w or w[0]==1 else ()
    return edges(w,-k)

def verify(w,gap):
    r=w.count('2');b=r+w.count('1')
    z,f=padding(w)
    start={trim(tuple(range(1,z+1))+tuple(x+z for x in B)) for (B,D),c in table(w).items()}
    S=list(schedule(w,gap))
    F=[start]
    for st,(x,k,k1) in S[:-1]:
        F.append({v for u in F[-1] for v in succ(u,x,k)})
    prev={u:image(u,*S[-1][0]) for u in F[-1] if len(u)<=b}
    assert len(set(prev.values()))==len(prev) and all(len(v)<=b+1 for v in prev.values())
    ans=0
    for (st,(x,k,k1)),W in reversed(list(zip(S[:-1],F))):
        cur={}
        for u in W:
            for v in succ(u,x,k):
                if v not in prev:continue
                u1=cur[u]=image(u,*st)
                assert prev[v] in succ(u1,x,k1),(w,gap,S,u,v,u1,prev[v],st,x,k,k1)
                ans+=1
        assert len(set(cur.values()))==len(cur)
        prev=cur
    return ans
if __name__=='__main__':
    for n in range(4,int(sys.argv[1])+1):
        total=0
        for suffix in product('012',repeat=n-1):
            w='0'+''.join(suffix)
            if valid(w):
                for gap in range(1,n+1):
                    total+=verify(w,gap)
        print(n,total,flush=True)
