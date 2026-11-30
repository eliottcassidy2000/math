from fractions import Fraction as F
from math import gcd
from itertools import product

def orbit(q,x):
    d=pow(2,-1,q);ans=[];y=x
    while not ans or y!=x:
        ans.append(y);y=y*d%q
    return ans

def matrix(q,sign):
    P=[]
    for x in range(q):
        o=orbit(q,(3*x+sign)*pow(2,-1,q)%q)
        a=[F(0)]*q
        for i,y in enumerate(o): a[y]=F(2**(len(o)-1-i),2**len(o)-1)
        P.append(a)
    return P

def dot(u,v): return sum(a*b for a,b in zip(u,v))
def mv(P,f): return [dot(r,f) for r in P]
def mm(A,B): return [[dot(r,c) for c in zip(*B)] for r in A]
def det(M):
    A=[list(x) for x in M];d=F(1);n=len(M)
    for i in range(n):
        k=next((j for j in range(i,n) if A[j][i]),None)
        if k is None:return 0
        if k!=i:A[k],A[i]=A[i],A[k];d=-d
        s=A[i][i];d*=s
        for j in range(i+1,n):
            z=A[j][i]/s
            if z:A[j][i:]=[a-z*b for a,b in zip(A[j][i:],A[i][i:])]
    return d
def accel(x,eps):
    y=3*x+eps;k=(y&-y).bit_length()-1
    return y>>k,k
def cylinder(q,x,eps,word):
    # Invert from final odd y=1 over the 2-adics, precision decreasing.
    A=sum(word)+1
    a=1;M=2
    for k in word[::-1]:
        M*=1<<k
        a=((1<<k)*a-eps)*pow(3,-1,M)%M
    assert M==1<<A
    z=a+M*((x-a)*pow(M,-1,q)%q)
    for k in word:
        b,h=accel(z,eps);assert h==k
        x=(3*x+eps)*pow(pow(2,k,q),-1,q)%q
        assert b%q==x
        z=b
def main():
    C=0
    for q in (7,9,11,15,21,25,27,35):
        for eps in (-1,1):
            P=matrix(q,eps)
            assert all(sum(r)==1 for r in P)
            for r in range(q):
              for w in product((1,2,3),repeat=3):
                cylinder(q,r,eps,w);C+=1
            if gcd(3,q)==1:
                assert all(sum(c)==1 for c in zip(*P))
                g=mv(P,[x*x-3*x for x in range(q)])
                L=lambda y: (y-eps)*pow(3,-1,q)%q
                assert [2*g[L(2*y)]-g[L(y)] for y in range(q)]==[x*x-3*x for x in range(q)]
                unused=set(range(q));den=1
                while unused:
                    o=orbit(q,min(unused));unused.difference_update(o)
                    den*=2**len(o)-1
                assert abs(det(P))==F(1,den)
            else:
                assert len(set(map(tuple,P)))==q//3
        print(q,'support arcs',sum(sum(x>0 for x in r) for r in P))
    for a in (1,2,3):
        P=matrix(3**a,1);Q=P
        for _ in range(a-1):Q=mm(Q,P)
        assert all(x==Q[0] for x in Q)
        assert sum(Q[0][i] for i in range(3**a) if i%3==1)==F(1,3)
    print('Exact CRT prefix witnesses:',C,'; inverse, determinant, and ternary stationary checks passed.')
if __name__=='__main__':main()
