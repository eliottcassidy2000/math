#!/usr/bin/env python3
from math import gcd
from itertools import product

I=((1,0),(0,1))
def mul(A,B):
    return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(len(B)))
                       for j in range(len(B[0]))) for i in range(len(A)))
def pw(A,m):
    B=I
    for _ in range(m):B=mul(B,A)
    return B
def sub(A,c):
    return tuple(tuple(v-c*(i==j) for j,v in enumerate(row)) for i,row in enumerate(A))
def smith(A):
    d=gcd(*(v for row in A for v in row))
    det=abs(A[0][0]*A[1][1]-A[0][1]*A[1][0])
    return (d,det//d) if d else (0,0)

def lift(z):
    n=z+2
    return tuple(tuple(int((i<2 and (j>=2 or j==(1-i))) or (i>=2 and j==0))
                       for j in range(n)) for i in range(n))
def line(k):
    Q=[(x,y) for x in range(k+1) for y in range(k+1) if x!=y]
    return tuple(tuple(int(y==r) for r,s in Q) for x,y in Q)

def main():
    for z,a,b in [(2,2,-1),(6,3,-2),(56,8,-7)]:
        T=((1,z),(1,0));D=lift(z)
        E=tuple((int(i<2),int(i>=2)) for i in range(z+2))
        assert mul(D,E)==mul(E,T)
        for m in range(1,9):
            u=(a**m-b**m)//(a-b)
            for k in (1,3,7):
                s=smith(sub(pw(T,m),k))
                d=gcd(b**m-k,u)
                assert s==(d,abs((a**m-k)*(b**m-k))//d)
        print('weight, gap, one and two iterate Smith factors:',z,a-b,
              smith(sub(T,1)),smith(sub(pw(T,2),1)))
    T=((1,2),(1,0))
    assert [smith(sub(pw(T,m),1)) for m in (3,6)]==[(1,14),(21,0)]
    print('weight 2 at m=3,6:',[(1,14),(21,0)])
    T=((1,56),(1,0))
    print('weight 56 at m=2 and shifts 1,3,7:',[smith(sub(pw(T,2),c)) for c in (1,3,7)])
    for k in range(1,8):
        A=line(k);S=mul(A,A)
        assert all(S[i][j]+A[i][j]==1 for i,j in product(range(len(A)),repeat=2))
    print('mixed line-digraph controls through degree 7')
    # Check split versus glued and polynomial derivative at the collided primes.
    for r,s,p,period in [(1,-2,3,3),(2,-3,5,20),(7,-8,3,3),(7,-8,5,20)]:
        A=((r,1),(0,s));D=((r,0),(0,s))
        assert next(m for m in range(1,21)
                    if all(x%p==0 for R in sub(pw(A,m),1) for x in R))==period
        assert smith(sub(A,r%p))!=smith(sub(D,r%p))
        print('collided Moore modes, prime, transfer period:',(r,s),p,period)
if __name__=='__main__':
    main()
