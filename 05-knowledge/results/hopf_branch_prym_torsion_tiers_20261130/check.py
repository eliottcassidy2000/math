import itertools as I
from math import gcd
import sympy as S
T=S.symbols('T')
def coeffs(p,d):
    if d==1:return [0]
    for tip in range(1,p**d):
        a=[tip//p**i%p for i in range(d)]
        if a[0] and S.Poly(T**d+sum(c*T**i for i,c in enumerate(a)),T,modulus=p).is_irreducible:return a

def field(p,d):
    q=p**d
    f=coeffs(p,d)
    def digits(a):return tuple(a//p**i%p for i in range(d))
    v=[digits(a) for a in range(q)]
    weights=[p**i for i in range(d)]
    def enc(a):return sum(c*j for c,j in zip(a,weights))
    def mul(a,b):
        w=[0]*(2*d-1)
        for i,c in enumerate(v[a]):
            if c:
                for j,e in enumerate(v[b]):w[i+j]+=c*e
        for i in range(2*d-2,d-1,-1):
            h=w[i]%p
            if h:
                for j,c in enumerate(f):w[i-d+j]-=h*c
        return enc([c%p for c in w[:d]])
    def powr(a,n):
        r=1
        while n:
            if n&1:r=mul(r,a)
            a=mul(a,a);n//=2
        return r
    divs=list(S.factorint(q-1))
    g=next(a for a in range(1,q) if all(powr(a,(q-1)//b)!=1 for b in divs))
    P=[1];L=[-1]*q
    for i in range(q-1):
        L[P[-1]]=i
        if i<q-2:P.append(mul(P[-1],g))
    def ch(a):return 0 if not a else (-1 if L[a]&1 else 1)
    def C(a,b):return a//p*p+(a+b)%p
    def X(a,b):return 0 if not a or not b else P[(L[a]+L[b])%(q-1)]
    def add(a,b):return enc([(v[a][i]+v[b][i])%p for i in range(d)])
    return q,ch,C,X,add

def good(p,a):
    if a==p:return True
    t=pow(a,4,p)
    return (t+1)*(t*t-34*t+1)%p!=0
def bank(p):
    pts=[a for a in range(p+1) if good(p,a)]
    return list(I.combinations(pts,2))
def scan(p):
    pairs=bank(p)
    ns=[]
    if p in (5,7):
        base=S.Poly((T**4+1)*(T**8-34*T**4+1),T,modulus=p)
        for a,b in I.product(range(p),repeat=2):
            Q=S.Poly(T*T+a*T+b,T,modulus=p)
            if Q.is_irreducible and S.gcd(base,Q).degree()==0:ns.append((a,b))
    keys=[('split',a,b) for a,b in pairs]+[('nonsplit',a,b) for a,b in ns]
    traces={key:[] for key in keys}
    for d in range(1,7):
        q,ch,C,X,add=field(p,d)
        for key in keys:
            typ,a,b=key
            traces[key].append(0 if typ=='split' and b==p else -1)
        for x in range(q):
            y=X(x,x);u=X(y,y)
            v=ch(C(u,1))*ch(C(add(u,X((-6)%p,y)),1))*ch(C(add(u,X(6%p,y)),1))
            if not v:continue
            c=[ch(C(x,-r)) for r in range(p)]+[1]
            for a,b in pairs:traces['split',a,b][-1]-=v*c[a]*c[b]
            for a,b in ns:traces['nonsplit',a,b][-1]-=v*ch(C(add(y,X(a,x)),b))
    trace=-sum((lambda k: -1 if k==p-1 else k)(pow((x*x*x-36*x)%p,(p-1)//2,p)) for x in range(p))
    def pol(ts,sg):
        ts=[x*sg**(j+1) for j,x in enumerate(ts)]
        a=[1]
        for k in range(1,7):
            v=-sum(a[k-j]*ts[j-1] for j in range(1,k+1))
            assert v%k==0
            a.append(v//k)
        return S.Poly(sum(a[j]*T**j for j in range(7))+sum(a[j]*p**(6-j)*T**(12-j) for j in range(6)),T)
    divisor=S.Poly(1-trace*T+p*T*T,T)
    out=[]
    for ab,ts in traces.items():
        for sg in [1,-1]:
            f=pol(ts,sg)
            if f.rem(divisor).is_zero:
                k=0
                while f.rem(divisor).is_zero:k+=1;f=f.exquo(divisor)
                out.append((ab,sg,k,ts))
    print("p",p,"pairs",len(pairs),"good nonsplit",ns,"trace",trace,"survivors",out,flush=True)
    if p==5: assert len(pairs)==15 and len(ns)==4 and len(out)==8 and all(a[0][0]=='nonsplit' for a in out)
    return out

def prove(p, f, label):
    g=(S.degree(f,T)-1)//2
    f=S.Poly(f,T); fmod=S.Poly(f,T,modulus=p)
    if S.gcd(fmod,fmod.diff()).degree()>0 or fmod.degree()!=f.degree():
        print("bad",p,label,flush=True);return
    cc=[int(c)%p for c in fmod.all_coeffs()]
    tr=[]
    for d in range(1,g+1):
        q,ch,C,X,add=field(p,d)
        tot=ch(cc[0]) if f.degree()%2==0 else 0
        for x in range(q):
            y=0
            for c in cc:y=C(X(y,x),c)
            tot+=ch(y)
        tr.append(-tot)
    a=[1]
    for k in range(1,g+1):
        v=-sum(a[k-j]*tr[j-1] for j in range(1,k+1))
        assert v%k==0
        a.append(v//k)
    L=S.Poly(sum(a[j]*T**j for j in range(g+1))+sum(a[j]*p**(g-j)*T**(2*g-j) for j in range(g)),T)
    ap=-sum((lambda k: -1 if k==p-1 else k)(pow((x*x*x-36*x)%p,(p-1)//2,p)) for x in range(p))
    rem=L.rem(S.Poly(1-ap*T+p*T*T,T))
    print("new",p,label,tr,S.factor(L.as_expr()),rem.as_expr(),flush=True)

if __name__=='__main__':
    scan(5)
    scan(7)
    D=(T**4+1)*(T**4-6*T*T+1)*(T**4+6*T*T+1)
    for p in (5,):
        for a in (-2,2):
            f=S.cancel(D/(T*T+a*T-1))
            prove(p,f,("overlap",a))



    import pathlib, subprocess, tempfile
    with tempfile.TemporaryDirectory() as tmp:
        exe=str(pathlib.Path(tmp)/'p11')
        cpp=pathlib.Path(__file__).with_name('pointcount11.cpp')
        subprocess.run(['g++','-O3',str(cpp),'-o',exe],check=True)
        rows=[list(map(int,row.split()[1:])) for row in subprocess.check_output([exe],text=True).splitlines()]
    p=11
    for tr,target,pair in zip(zip(*rows),[2560,1152,256],[(7,8),(14,-13),(21,-13)]):
        a,b=pair
        for prime in (5,7,11):
            ff=S.Poly(D*(T*T+a*T+b),T,modulus=prime)
            assert S.gcd(ff,ff.diff()).degree()==0
        co=[1]
        for k in range(1,7):
            v=-sum(co[k-j]*tr[j-1] for j in range(1,k+1))
            assert v%k==0
            co.append(v//k)
        L=sum(co[j]*T**j for j in range(7))+sum(co[j]*p**(6-j)*T**(12-j) for j in range(6))
        rem=S.rem(L,1+11*T*T,T)
        assert rem==S.Rational(target,1331)
        print("p11",pair,tr,"remainder",rem)
    tiers=[2,3,5,7,9,13,21];weights=[4,3,3,1,2,1,1]
    assert sum(tiers)==60 and sum(x*y for x,y in zip(tiers,weights))==91
    assert sum([4,9,15,7,18,13,21])==87
    print("Threshold sums: legacy distinct/weighted 59/87; corrected 60/91.")
