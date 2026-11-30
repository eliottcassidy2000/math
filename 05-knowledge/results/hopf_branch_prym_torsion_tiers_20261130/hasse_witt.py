import sympy as S
from itertools import product
T=S.symbols('T')
def conv(a,b,p,cap):
    z=[0]*min(len(a)+len(b)-1,cap+1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b[:len(z)-i]):z[i+j]=(z[i+j]+x*y)%p
    return z
def pwr(a,n,p,cap):
    r=[1]
    while n:
        if n&1:r=conv(r,a,p,cap)
        a=conv(a,a,p,cap);n//=2
    return r
def det(A,p):
    A=[row[:] for row in A];v=1
    for j in range(len(A)):
        k=next((k for k in range(j,len(A)) if A[k][j]),None)
        if k is None:return 0
        if k!=j:A[k],A[j]=A[j],A[k];v=-v
        v=v*A[j][j]%p
        for k in range(j+1,len(A)):
            r=A[k][j]*pow(A[j][j],-1,p)%p
            if r:
                for l in range(j,len(A)):A[k][l]=(A[k][l]-r*A[j][l])%p
    return v%p
D=[1]+[0]*3+[-33]+[0]*3+[-33]+[0]*3+[1]
for p in (17,53):
    a=[x%p for x in D]
    dpoly=S.Poly(sum(v*T**i for i,v in enumerate(a)),T,modulus=p)
    assert S.gcd(dpoly,dpoly.diff()).degree()==0
    L=pwr(a,(p-1)//2,p,6*p-1)
    def chi(x):
        z=pow(x%p,(p-1)//2,p)
        return -1 if z==p-1 else z
    trace=-sum(chi(x**3-36*x) for x in range(p))
    counts={'split':[0,0,0],'nonsplit':[0,0,0]}
    for q in [[b,1] for b in range(p)]+[[b,c,1] for b,c in product(range(p),repeat=2) if (c*c-4*b)%p]:
        kind='split' if len(q)==2 or chi(q[1]**2-4*q[0])==1 else 'nonsplit'
        arr=counts[kind]
        F=S.Poly(sum(v*T**i for i,v in enumerate(q)),T,modulus=p)
        if S.gcd(dpoly,F).degree()>0:
            arr[0]+=2;continue
        t=conv(L,pwr(q,(p-1)//2,p,6*p-1),p,6*p-1)
        A=[[t[i*p-j] if i*p-j<len(t) else 0 for j in range(1,7)] for i in range(1,7)]
        for u in (trace,-trace):
            arr[1]+=1
            arr[2]+=det([[(v-u*(i==j))%p for j,v in enumerate(row)] for i,row in enumerate(A)],p)==0
    assert counts['split'][2]==0
    if p==53:assert counts=={'split':[0,2862,0],'nonsplit':[12,2744,24]} and trace==14
    print('Hasse–Witt screen',p,'trace',trace,'bad/tested/passing:',counts)
