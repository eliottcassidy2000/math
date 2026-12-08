# All checks use exact arithmetic.
from math import comb, gcd

def field(p, f, L):
    q=p**f
    D=[[(x//(p**i))%p for i in range(f)] for x in range(q)]
    def sub(x,y):
        return sum(((a-b)%p)*p**i for i,(a,b) in enumerate(zip(D[x],D[y])))
    def mul(x,y):
        if f==1:
            return x*y%p
        z=[0]*(2*f-1)
        for i,a in enumerate(D[x]):
            for j,b in enumerate(D[y]):
                z[i+j]+=a*b
        for k in range(2*f-2,f-1,-1):
            for i,c in enumerate(L):
                z[k-f+i]-=z[k]*c
        return sum((c%p)*p**i for i,c in enumerate(z[:f]))
    squares={mul(x,x) for x in range(1,q)}
    if 0 in squares or len(squares)!=(q-1)//2:
        raise ValueError((p,f,L))
    chi=[0]+[1 if x in squares else -1 for x in range(1,q)]
    t=[sum(chi[y]*chi[sub(y,1)]*chi[sub(y,a)] for y in range(q)) for a in range(q)]
    M=-sum(chi[a]*chi[x]*chi[sub(x,1)]*chi[sub(x,a)]*t[a]*t[x]
           for a in range(q) for x in range(q))
    h=(q-1)//2
    B=sum((-1)**i*comb(h,i)**2*comb(h,j)**3*comb(h,i+j)
          for i in range(h+1) for j in range(h+1-i))
    if (-M-1-(-1)**h*B)%p:
        raise ValueError((q,M))
    return M

primes=[3,5,7,11,19,29,31,43]
mb={p:field(p,1,[]) for p in primes}
for p,f,L in [(3,2,[1,0]),(3,3,[2,2,0]),(5,2,[2,0]),(7,2,[1,0]),(5,3,[1,1,0])]:
    M=field(p,f,L)
    if (-M-1-pow(-mb[p]-1,f,p))%p:
        raise ValueError((p,f,M))

def clock(w):
    if w==1: return {0}
    G={1}
    todo=[1]
    while todo:
        z=todo.pop()
        for t in (2*z%w,3*z%w):
            if t not in G:
                G.add(t)
                todo.append(t)
    return G

def T(u,v):
    u=(3*u+v)//2 if u&1 else u//2
    d=gcd(u,v)
    return u//d,v//d

def check(u,v):
    # Start with entry if already in the bounded window.
    w=v
    B=0
    while w%3==0:
        B+=(8*w//5).bit_length()
        w//=3
    G=clock(w)
    B+=3*len(G)
    states=set()
    g=gcd(u,v)
    u,v=u//g,v//g
    for j in range(B+1):
        # A safe prefix after the inherited entry must stay in this window.
        if not (-v<=2*u and 5*u<8*v):
            return
        if (u,v) in states:
            return
        states.add((u,v))
        u,v=T(u,v)
    raise ValueError((u,v,B))

for v in range(1,501,2):
    for u in range(-(v//2),(8*v+4)//5):
        if gcd(u,v)==1:
            check(u,v)
print("13 fields and reduced rational window tests passed")
