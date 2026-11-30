from itertools import product
import sympy as S

def ring(p,d):
    # irreducible simple choices at p=5, d<=3
    f={1:[0],2:[2,0],3:[1,1,0]}[d]
    z=(0,)*d; one=(1,)+(0,)*(d-1)
    def add(a,b):return tuple((x+y)%p for x,y in zip(a,b))
    def mul(a,b):
        v=[0]*(2*d-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):v[i+j]=(v[i+j]+x*y)%p
        for j in range(2*d-2,d-1,-1):
            for i,c in enumerate(f):v[j-d+i]=(v[j-d+i]-v[j]*c)%p
        return tuple(v[:d])
    def power(a,e):
        b=one
        while e:
            if e%2:b=mul(a,b)
            a=mul(a,a);e//=2
        return b
    return z,one,add,mul,power
T=S.symbols("T")
for p in (5,):
    traces=[]
    for d in (1,2,3):
        z,one,add,mul,powr=ring(p,d)
        if d>1:
            f={2:T*T+2,3:T**3+T+1}[d]
            assert S.Poly(f,T,modulus=p).is_irreducible
        def c(x):return (x%p,)+(0,)*(d-1)
        def chi(a):
            if a==z:return 0
            b=powr(a,(p**d-1)//2)
            assert b in (one,c(-1))
            return 1 if b==one else -1
        tr=[]
        for sg in (-1,1):
            sm=0
            for u in product(range(p),repeat=d):
                u2=mul(u,u)
                val=add(u,c(2*sg))
                for a in (-2,-8,4):val=mul(val,add(u2,c(a)))
                sm-=chi(val)
            tr.append(sm)
        traces.append(tr)
    for i in range(2):
        c=[1]
        for k in range(1,4):
            c.append(-sum(c[k-j]*traces[j-1][i] for j in range(1,k+1))//k)
        L=sum(c[j]*T**j for j in range(4))+sum(c[j]*p**(3-j)*T**(6-j) for j in range(3))
        r=S.rem(L,1+2*T+5*T*T,T)
        assert r == (32-16*T)/25
        print(p,i,[tr[i] for tr in traces],L,r)

def involutions(seq):
    if not seq:
        yield {}
        return
    a=seq[0]
    for i in range(1,len(seq)):
        b=seq[i]
        for d in involutions(seq[1:i]+seq[i+1:]):
            yield d | {a:b,b:a}
tau=[0,1,2,3,5,4,7,6]
count=sum(all(g[tau[x]]==tau[g[x]] and g[x]!=tau[x] for x in range(8)) for g in involutions(list(range(8))))
assert count==6
print("All 105 pairings with 8 sockets checked: 6 equivariant with no reversed edge.")
for n in [3,5,7,9,11]:
    M=(1<<n)-1
    rot=lambda x: ((x<<1)&M)|(x>>(n-1))
    rev=lambda x: int(f'{x:0{n}b}'[::-1],2)
    unseen=set(range(1<<n)); achiral=0
    while unseen:
        y=x=min(unseen); O={x}
        while (y:=rot(y))!=x: O.add(y)
        unseen-=O
        assert len(O)%2 and all((M^w) not in O for w in O)
        if rev(x) in O: achiral+=1;assert sum(rev(w)==w for w in O)==1
        else: assert not any(rev(w)==w for w in O)
    assert achiral==1<<((n+1)//2)
print("5 odd-length necklace models checked against exact socket invariants.")

h=[1,1,1]
for n in range(3,15):h.append(h[n-1]+2*sum(h[n-l] for l in range(3,n+1,2)))
blue=[]
for n in range(4,23):
    k=n//2
    edge=lambda a,b: b==a+1 or a>=b+2
    ok=lambda a: edge(a,k if n%2 else n-1-a)
    D=[{} for m in range(1<<k)]
    for v in range(n):
        j=min(v,n-1-v)
        if j<k:D[1<<j][v]=1
    for m in range(1,1<<k):
        for v,a in D[m].items():
            for w in range(n):
                j=min(w,n-1-w)
                if j<k and not(m>>j&1) and edge(v,w):
                    row=D[m|(1<<j)]
                    row[w]=row.get(w,0)+a
    b=sum(v for a,v in D[-1].items() if ok(a))
    assert b==h[k+1]
    blue.append(b)
print("Tribonacci gate blue sockets, n=4..22:",blue)
