from itertools import product
from fractions import Fraction
from math import isqrt


def T(u,k): return u*(u+1)//2-k


def bounded(k):
    C=8*k-3
    A=set(range(-9,10,2))
    A={a for a in A if abs(a)<=2 or (abs(a)-2)**2<=C+4}
    while (B:={a for a in A if (a*a-C)//4 in A}) != A:A=B
    cyc={a for a in A if any(iterate(a,k,j)==a for j in range(1,len(A)+1))}
    return sorted(A),sorted(cyc)


def iterate(a,k,j):
    for _ in range(j):a=(a*a-(8*k-3))//4
    return a


def main():
    assert [bounded(k) for k in range(7)]==[
        ([-3,-1,1,3],[1,3]),([-5,-3,-1,1,3,5],[-1,5]),
        ([-5,-3,-1,1,3,5],[-3,-1]),([-7,-5,-3,-1,1,3,5,7],[-5,-3,1,7]),
        ([-7,-5,-3,-1,1,3,5,7],[-7,-1,5]),([-7,-5,-3,3,5,7],[-7,3]),
        ([-9,-5,-3,3,5,9],[-5,9])]
    ans=[]
    for e,f,g in product((-1,1),repeat=3):
        if e*f*g!=1: continue
        a,b,c=e,2*f,4*g
        U=sorted(((a+b-c-1)//2,(a+c-b-1)//2,(b+c-a-1)//2))
        for i in (1,2):
            K={T(u,0)-U[(j+i)%3] for j,u in enumerate(U)}
            if len(K)==1:ans.append((U,i,K.pop()))
    assert ans==[([-4,-1,2],2,4)]
    for e in range(2,12):
        A=4**(e-1);C=A*A+A+1
        assert C+A==(A+1)**2 and C-3*A==(A-1)**2
    for k in range(-2,8):
        for r in range(1,10):
            def word(x):
                a=0
                for j in range(r):a|=(x&1)<<j;x=T(x,k)
                return a
            assert len({word(x) for x in range(1<<r)})==1<<r
    A=[83]
    for j in (10,8,7,5,8,10): A.append(j*j-A[-1])
    assert A==[83,17,47,2,23,41,59]
    f=lambda a:Fraction(a*a-29,4)
    assert f(-7)==5 and f(5)==-1 and f(-7)-f(5)==(49-25)//4
    assert T(-4,4)==2 and T(2,4)==-1 and T(-1,4)==-4
    print('Denominator-16 finite head, three-cycle sign table, dyadic coexistence, parity and prime transport all agree.')


if __name__=='__main__':main()
