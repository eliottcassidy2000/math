from fractions import Fraction as F
from math import gcd

def chain(q):
    A=[[F(0)]*(2*q) for _ in range(2*q)]
    h=pow(2,-1,q)
    for x in range(q):
        A[x][q+(3*x+1)%q]=1
        A[q+x][h*x%q]=A[q+x][q+h*x%q]=F(1,2)
    return A

def solve(A,B):
    M=[[F(x) for x in a]+[F(b)] for a,b in zip(A,B)]
    for i in range(len(M)):
        j=next(k for k in range(i,len(M)) if M[k][i])
        M[i],M[j]=M[j],M[i]
        z=M[i][i];M[i]=[x/z for x in M[i]]
        for j in range(len(M)):
            if j!=i and M[j][i]:
                a=M[j][i]
                M[j]=[x-a*y for x,y in zip(M[j],M[i])]
    return [r[-1] for r in M]

def mean(A,s):
    I=[j for j in range(len(A)) if j!=s]
    h=solve([[int(i==j)-A[i][j] for j in I] for i in I],[1]*len(I))
    return 1+sum(A[s][j]*v for j,v in zip(I,h))

def station(A):
    n=len(A);B=[[A[j][i]-int(i==j) for j in range(n)] for i in range(n-1)]
    return solve(B+[[1]*n],[0]*(n-1)+[1])

def check_short(q,A,limit):
    # Exact live mass by primal step, versus residue/parity cylinder model.
    # Start from all odd lifts of residue 1, one for each odd mod 2^(limit+1).
    h=1<<(limit+1)
    x0=[x+h*((1-x)*pow(h,-1,q)%q) for x in range(1,h,2)]
    seq=[F(0)]*(2*q);seq[1]=1
    for _ in range(limit):
        x0=[3*x+1 if x&1 else x//2 for x in x0]
        counter=[F(0)]*(2*q)
        for x in x0:counter[(0 if x&1 else q)+x%q]+=F(2,h)
        seq=[sum(v*A[i][j] for i,v in enumerate(seq)) for j in range(2*q)]
        assert seq==counter

def main():
    for q in (3,5,7,9,11,15,21,25,27):
        A=chain(q);check_short(q,A,8)
        ret=mean(A,1);pi=station(A)
        assert sum(pi[:q])==F(1,3) and ret*pi[1]==1
        if gcd(3,q)==1:assert ret==3*q
        if q==9:assert ret==F(189,8)
        print(q,'mean primal return to odd 1:',ret)
    print('All finite-phase laws checked against actual inputs through eight steps.')
if __name__=='__main__':main()
