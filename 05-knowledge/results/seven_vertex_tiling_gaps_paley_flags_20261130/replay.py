from collections import Counter, defaultdict
from itertools import combinations, permutations
from functools import cache
def masks(n):
    free=[(i,j) for i,j in combinations(range(n),2) if j>i+1]
    def A(t):
        M=[0]*n
        for i in range(n-1):M[i]|=1<<(i+1)
        for k,(i,j) in enumerate(free):
            if t>>k&1:M[j]|=1<<i
            else:M[i]|=1<<j
        return tuple(M)
    def paths(M):
        def dfs(left,p):
            if not left:
                yield p;return
            q=M[p[-1]]&left
            while q:
                b=q&-q;q-=b
                yield from dfs(left-b,p+(b.bit_length()-1,))
        full=(1<<n)-1
        for i in range(n):yield from dfs(full^(1<<i),(i,))
    def mask(M,p):
        return sum(((M[p[j]]>>p[i])&1)<<k for k,(i,j) in enumerate(free))
    def tau(t):
        idx={x:k for k,x in enumerate(free)}
        return sum(((t>>k)&1)<<idx[n-1-j,n-1-i] for k,(i,j) in enumerate(free))
    return free,A,paths,mask,tau
def classes(n):
    free,A,paths,mask,tau=masks(n)
    seen=set()
    for t in range(1<<len(free)):
        if t in seen:continue
        M=A(t); q=Counter(mask(M,p) for p in paths(M))
        h=sum(q.values()); c=len(q);a=h//c
        if set(q.values())!={a} or t!=min(q):raise AssertionError
        seen.update(q)
        b=sum(tau(x)==x for x in q)
        yield t,h,a,c,b,min(tau(x) for x in q)
    if len(seen)!=1<<len(free):raise AssertionError
def paley(p):
    QR={i*i%p for i in range(1,p)}
    M=tuple(sum(1<<j for j in range(p) if (j-i)%p in QR) for i in range(p))
    @cache
    def end(i,S):
        if not S:return 1
        q=M[i]&S;r=0
        while q:
            b=q&-q;q-=b;r+=end(b.bit_length()-1,S-b)
        return r
    h=p*end(0,((1<<p)-1)^1)
    _,_,_,mask,_=masks(p)
    t=mask(M,range(p))
    return h,h//(p*(p-1)//2),t
def edge_flags(p):
    M=tuple(sum(1<<j for j in range(p) if (j-i)%p in {k*k%p for k in range(1,p)}) for i in range(p))
    ending=Counter();blue=Counter();seams=Counter()
    def dfs(pth,left):
        if not left:
            ending[pth[-1]]+=1
            seams[((pth[-1]-pth[-2])%p,pth[-1])]+=1
            c=pth[-1]
            if all((a+b)%p==c for a,b in zip(pth,reversed(pth))):blue[c]+=1
            return
        q=M[pth[-1]]&left
        while q:
            b=q&-q;q-=b;dfs(pth+(b.bit_length()-1,),left-b)
    dfs((0,1),((1<<p)-1)^3)
    return ending,blue,sum(ending.values()),sum(blue.values()),sum(ending[v] for v in ending if M[v]&1),seams
def aut_paley(p):
    Q={j*j%p for j in range(1,p)}; N=set(range(1,p))-Q
    q=sorted(Q);r=sorted(N)
    maps=[]
    for a in permutations(q):
        for b in permutations(r):
            f={0:0,**dict(zip(q,a)),**dict(zip(r,b))}
            if all(((i-j)%p in Q)==((f[i]-f[j])%p in Q) for i,j in combinations(range(p),2)):
                maps.append(f)
    if len(maps)!=(p-1)//2 or not all(all(f[i]==f[1]*i%p for i in range(p)) for f in maps):raise AssertionError
    return p*len(maps)
def main():
    rows=list(classes(7))
    hist=Counter(c if t==r else 2*c for t,h,a,c,b,r in rows if t<=r)
    if len(rows)!=456 or sum(hist.values())!=272 or sum(k*v for k,v in hist.items())!=32768:raise AssertionError
    if any(hist.get(v,0) for v in (7,14,21,42)):raise AssertionError
    print('n=7: 32768 tilings, 456 classes, 272 converse-merged nodes')
    print('n=7 merged mass histogram below 50:',sorted((k,v) for k,v in hist.items() if k<50))
    for p in (3,7,11):
        he,mass,_=paley(p);g=aut_paley(p);h,b,t,s,c,seams=edge_flags(p)
        if t!=mass or he!=g*t:raise AssertionError
        if any(v!=seams[pow(last,-1,p),d*pow(last,-1,p)%p] for (last,d),v in seams.items()):raise AssertionError
        if any((seams[1,d]-b[d])%2 for d in range(p)):raise AssertionError
        print('Paley',p,'Aut H presentations blue closed:',g,he,t,s,c)
        print('  terminal total / blue:',sorted(h.items()),sorted(b.items()))
        if p==7:print('  (last step, terminal) counts:',sorted(seams.items()))
    for n in (3,7,11):
        chord=[(i,j) for i,j in combinations(range(n),2) if j-i>=2]
        fixed=sum(i+j==n-1 for i,j in chord)
        full=sum((j-i)%2==0 for i,j in chord)
        if fixed!=(n-1)//2 or full!=((n-1)//2)**2:raise AssertionError
        print('path gauge',n,'dimension, fixed positions, converse displacement support:',len(chord),fixed,full)
if __name__=='__main__':main()
