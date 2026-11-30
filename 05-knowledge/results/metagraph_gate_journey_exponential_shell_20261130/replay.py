from collections import Counter,deque
from itertools import combinations
def bfs(adj):
    seen={0:0}; todo=deque([0])
    while todo:
        u=todo.popleft()
        for v in adj[u]:
            if v not in seen:seen[v]=seen[u]+1;todo.append(v)
    return seen
def run(n):
    E=[(i,j) for i,j in combinations(range(n),2) if j>i+1]; ix={e:k for k,e in enumerate(E)}
    f=[ix[n-1-j,n-1-i] for i,j in E]
    def refl(x):return sum(((x>>k)&1)<<j for k,j in enumerate(f))
    def A(t):
        a=[0]*n
        for i in range(n-1):a[i]|=1<<(i+1)
        for k,(i,j) in enumerate(E):
            if t>>k&1:a[j]|=1<<i
            else:a[i]|=1<<j
        return a
    def pm(a):
        def go(s,p):
            if not s:
                yield sum(((a[p[j]]>>p[i])&1)<<k for k,(i,j) in enumerate(E));return
            q=s&a[p[-1]]
            while q:
                b=q&-q;q-=b
                yield from go(s-b,p+(b.bit_length()-1,))
        for i in range(n):yield from go(((1<<n)-1)^(1<<i),(i,))
    N=1<<len(E); owner={}; mas={}
    for m in range(N):
        if m in owner:continue
        S=set(pm(A(m)))
        for x in S:owner[x]=m
        mas[m]=S
    pair={m:min(m,owner[refl(m)]) for m in mas}
    adj={k:set() for k in set(pair.values())}; blue={k:set() for k in adj}
    fixed={};updates=0
    for m in range(N):
        p,q=pair[owner[m]],pair[owner[m^(N-1)]]
        adj[p].add(q)
        if refl(m)==m:
            blue[p].add(q)
            flips=A(m); old=flips[:]
            for i in range(n-1):flips[i]^=1<<(i+1);flips[i+1]^=1<<i
            def ownerport(a,i,j):
                P=(i,n-1-i);Q=(j,n-1-j)
                for v in P:
                    if all(a[v]>>w&1 for w in Q):return i,v
                for v in Q:
                    if all(a[v]>>w&1 for w in P):return j,v
                raise ValueError
            for i,j in combinations(range(n//2),2):
                o,_=ownerport(old,i,j); new=ownerport(flips,i,j)
                want=((j,j) if o==i else (i,n-1-i)) if j==i+1 else ownerport(old,i,j)
                if new!=want:raise ValueError
                updates+=1
            if n%2:
                a=A(m); c=n//2;b=0
                for i in range(c):
                    z=n-1-i
                    w=i if a[i]>>z&1 else z
                    b+=(a[c]>>w)&1
                if fixed.setdefault(p,b)!=b:raise ValueError
    dn,db=bfs(adj),bfs(blue)
    print(n,'all:',sorted(Counter(dn.values()).items()),'blue:',sorted(Counter(db.values()).items()),'self-converse',sum(owner[refl(m)]==m for m in mas),'fold tests',updates,flush=True)
    def score(m):
        s=sorted(z.bit_count() for z in A(m))
        return sum(abs(a-b) for a,b in enumerate(s))//2
    def F(m):
        return sum(1 for i,j,k in combinations(range(n),3) if (int(A(m)[i]>>j&1)+int(A(m)[j]>>k&1)+int(A(m)[k]>>i&1))%3==0)
    if n%2:
        for m in fixed:
            if any(abs(fixed[m]-fixed[q])!=1 for q in blue[m]):raise ValueError
            if n<=7 and (F(m)-fixed[m])%2:raise ValueError
        print('  d b D deficit stats',Counter((d-fixed[m])//2 for m,d in db.items()),'b>D',[(m,db[m],fixed[m],score(m)) for m in db if fixed[m]>score(m)][:8],flush=True)
        print('  strict bound',[(m,d,fixed[m],score(m),F(m),len(mas[m])) for m,d in db.items() if d>max(fixed[m],score(m))][:8],flush=True)
    return dn,db
if __name__=='__main__':
    for n in range(3,8):run(n)
