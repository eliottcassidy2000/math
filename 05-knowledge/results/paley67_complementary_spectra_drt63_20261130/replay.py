from itertools import combinations
from collections import Counter,defaultdict
p=67;Q={k*k%p for k in range(1,p)}
def arc(a,b):return (b-a)%p in Q
def cc(X):
    n=len(X); A=[[int(arc(x,y)) for y in X] for x in X]
    B=[[int(i==j) for j in range(n)] for i in range(n)];tr=[0]; out=[1]
    for k in range(1,n+1):
        B=[[sum(A[i][l]*B[l][j] for l in range(n)) for j in range(n)] for i in range(n)]
        tr.append(sum(B[i][i] for i in range(n)))
        out.append(-sum(out[k-j]*tr[j] for j in range(1,k+1))//k)
    return tuple(out)
def scores(X):return tuple(sorted(Counter(sum(arc(i,j) for j in range(p) if j not in X) for i in range(p) if i not in X).items()))
def deck(X):return Counter(cc(sorted(X|{x})) for x in range(p) if x not in X)
def half(b,X):
    pairs=[{k,b-k} for k in range(1,b//2) if k not in X]
    def rec(pos,L,trail):
        if not L:return trail if arc(pos,b//2) else None
        for i,bucket in enumerate(L):
            for x in sorted(bucket):
                if arc(pos,x):
                    w=rec(x,L[:i]+L[i+1:],trail+(x,))
                    if w is not None:return w
    a=rec(0,pairs,(0,))
    return None if a is None else a+(b//2,)+tuple(b-x for x in reversed(a))
def check(x):
    if not x:raise AssertionError('exact replay failed')
def qct(X):
    deg=[sum(arc(x,y) for y in X) for x in X]
    return 4-sum(d*(d-1)//2 for d in deg)
def coeff(t,c):
    ans=0
    for x in c:ans=t*ans+x
    return ans
def detmod(V,t,p):
    A=[[(t*(u==v)-int(arc(u,v)))%p for v in V] for u in V];ans=1
    for i in range(len(V)):
        j=next((j for j in range(i,len(V)) if A[j][i]),None)
        if j is None:return 0
        if j!=i:A[j],A[i]=A[i],A[j];ans=-ans
        e=A[i][i];ans=ans*e%p;ie=pow(e,-1,p)
        for j in range(i+1,len(V)):
            c=A[j][i]*ie%p
            if c:
                for k in range(i+1,len(V)):A[j][k]=(A[j][k]-c*A[i][k])%p
    return ans%p
def cross(F):
    p=31;D={i*i%p for i in range(1,p)}
    out=[set() for _ in range(2*p+1)]
    for i in range(p):
        out[2*p].add(i);out[i+p].add(2*p)
        for j in range(p):
            if (j-i)%p in D:out[i].add(j);out[j+p].add(i+p)
            if (j-i)%p in F:out[j+p].add(i)
            else:out[i].add(j+p)
    for u in range(63):
        check(len(out[u])==31)
        for v in range(u):check((u in out[v])!=(v in out[u]) and len(out[u]&out[v])==15)
    return Counter(sum(len(out[v]&out[w]&out[u])==3 for v,w in combinations(out[u],2)) for u in range(63))
def ff(x):
    z=x<<1
    return z^(37 if z&32 else 0)
def trace_set():
    def sq(a):
        b=a;c=0
        while b:
            if b&1:c^=a
            b>>=1;a=ff(a)
        return c
    z=1;E=[]
    for k in range(31):
        a=z;t=0
        for _ in range(5):t^=a;a=sq(a)
        check(t in (0,1))
        if not t:E.append(k)
        z=ff(z)
    check(z==1)
    return set(E)
def validate(x,w):
    V=w+tuple(range(13,67))
    check(len(V)==63 and set(V)==set(range(67))-x)
    check(all(arc(a,b) for a,b in zip(V,V[1:]+V[:1])))
    k=V.index(40);C=V[k:]+V[:k]
    check(C[-1]==39 and C==tuple((12-v)%67 for v in reversed(C)))
def main():
    c=Counter(qct((0,)+X) for X in combinations(range(1,67),3))
    check(c=={0:15840,1:11968,2:17952})
    print('full 4-deletion spectrum multiplicities',sorted((k,v*67//4) for k,v in c.items()))
    X={1,4,8,11};Y={2,3,9,10}
    validate(X,(0,10,5,9,6,3,7,2,12));validate(Y,(0,1,7,8,6,4,5,11,12))
    check(cc(sorted(X))==cc(sorted(Y))==(1,0,0,-2,-1))
    check(scores(X)==scores(Y)==((29,4),(30,15),(31,25),(32,15),(33,4)))
    D,E=deck(X),deck(Y)
    check(D[1,0,0,-4,-3,-2]==8 and E[1,0,0,-4,-3,-2]==16)
    print('same spectrum and scores; selected spectral card multiplicities',8,16)
    supports=[(0,4,8),(0,6,4,2,8),(0,6,7,4,1,2,8),tuple(range(9))]
    factors=[(1,-27,-81,-212,-285,-216,-88,-15),(1,-29,-58,-90,-60,-15),(1,-31,-31,-16),(1,-33)]
    for w,C in zip(supports,factors):
        X0=sorted(set(range(9))-set(w));a=len(X0); p0=cc(X0)
        for t in range(70):
            m=(t-33+17)*(-1)**a*coeff(-t-1,p0)-17*coeff(t,p0)
            check(coeff(t,C)==m)
            check(detmod([v for v in range(67) if v not in X0],t,1009)==(pow(t*t+t+17,33-a,1009)*m)%1009)
    print('four factored polynomials checked against 280 literal determinants mod 1009')
    F=trace_set()
    check(F=={1,2,4,7,8,14,15,16,19,23,25,27,28,29,30})
    for T in (F,{i*i%31 for i in range(1,31)}):check(all(len(T&{(x+a)%31 for x in T})==7 for a in range(1,31)))
    a=cross(F); b=cross({i*i%31 for i in range(1,31)})
    check(a=={0:32,5:31} and b=={0:63})
    print('63-site out-neighborhood fingerprint',a,b)
if __name__=='__main__':main()
