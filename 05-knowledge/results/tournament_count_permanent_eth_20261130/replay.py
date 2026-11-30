from itertools import permutations,product
from random import Random
from math import factorial,comb

def hpm(A):
    n=len(A)
    dp=[[0]*n for _ in range(1<<n)]
    for v in range(n):dp[1<<v][v]=1
    for s in range(1,1<<n):
        for v,c in enumerate(dp[s]):
            if c:
                for w,e in enumerate(A[v]):
                    if e and not (s>>w&1):dp[s|1<<w][w]+=c
    return sum(dp[-1])

def host(X,k):
    n=len(X);N=2*n+k
    A=[[0]*N for _ in range(N)]
    def arc(i,j,forward):
        A[i][j]=int(forward);A[j][i]=1-int(forward)
    for lo,hi in [(0,n),(n,2*n),(2*n,N)]:
        for i in range(lo,hi):
            for j in range(i+1,hi):arc(i,j,1)
    for i in range(n):
        for j in range(n):arc(n+i,j,X[i][j])
        for s in range(2*n,N):
            arc(i,s,1);arc(s,n+i,1)
    return A

def onto(k,r):
    return sum((-1)**(r-j)*comb(r,j)*j**k for j in range(r+1))

def permanent(X):
    return sum(prod_row(X,z) for z in permutations(range(len(X))))
def prod_row(X,s):
    v=1
    for i,j in enumerate(s):v*=X[i][j]
    return v

def check(X):
    n=len(X);R=n+1
    c=[0]*(R+1);H=[0]*(R+1)
    for k in range(1,R+1):
        H[k]=hpm(host(X,k))
        a=H[k]-sum(onto(k,r)*c[r] for r in range(1,k))
        c[k],rem=divmod(a,factorial(k))
        assert rem==0 and c[k]>=0
    assert c[R]==factorial(n)*permanent(X)
    z=[1]
    for i in range(R):
        t=[0]*(len(z)+1)
        for j,a in enumerate(z):t[j]-=i*a;t[j+1]+=a
        z=t
    F=factorial(R)*factorial(n)
    for M in (2,3,7,19):
        assert (sum(a*b for a,b in zip(z,H))%(M*F))//F==permanent(X)%M
    K=R*(5+(2*n+1)*(6*n+2).bit_length())
    k_count=sum(c[r]*onto(K,r) for r in range(1,R+1))
    q=(2*k_count+R**K)//(2*R**K)
    assert q==c[R]
    if n<=2:
        for k in (R+1,R+2):
            assert hpm(host(X,k))==sum(c[r]*onto(k,r) for r in range(1,R+1))
    return H[1:],c[1:]

def sq_t(X,Y):
    n=len(X); A=[[0]* (3*n) for _ in range(3*n)]
    for i in range(n):
        for j in range(n):
            A[i][n+j]=X[i][j]; A[n+j][i]=1-X[i][j]
            A[n+i][2*n+j]=Y[i][j]; A[2*n+j][n+i]=1-Y[i][j]
            A[2*n+j][i]=1
    for b in range(3):
        for i in range(n):
            for j in range(i+1,n):A[b*n+i][b*n+j]=1
    return [[sum(A[i][k]*A[k][2*n+j] for k in range(3*n)) for j in range(n)]
            for i in range(n)]

def main():
    total=0
    for n in (1,2,3):
        for bits in product((0,1),repeat=n*n):
            check([bits[i*n:(i+1)*n] for i in range(n)])
            total+=1
    rng=Random(20261130)
    for k in range(24):
        n=4
        X=[[rng.randrange(2) for j in range(n)] for i in range(n)]
        Y=[[rng.randrange(2) for j in range(n)] for i in range(n)]
        check(X)
        assert sq_t(X,Y)==[[sum(X[i][k]*Y[k][j] for k in range(n))
                            for j in range(n)] for i in range(n)]
    print('Checked',total,'complete inputs through side 3 and 24 seeded side-4 inputs.')
    print('2x2 all-ones, ordinary counts and slot coefficients:',check([[1,1],[1,1]]))
    print('Stirling readout, modular guards, one-query rounding, and two-walk products passed.')
if __name__=='__main__':main()
