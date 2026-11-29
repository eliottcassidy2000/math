#!/usr/bin/env python3
from fractions import Fraction as F
from math import isqrt, factorial

def log1to2(x,M):
    h=(x-1)/(x+1)
    assert 0<=h<=F(1,3)
    s=2*sum(h**(2*k+1)/F(2*k+1) for k in range(M))
    return s,2*h**(2*M+1)/((2*M+1)*(1-h*h))

def log_interval(x,M):
    j=x.numerator.bit_length()-x.denominator.bit_length()
    power=F(2)**j
    if x<power:
        j-=1;power/=2
    a,e=log1to2(F(2),M)
    b,f=log1to2(x/power,M)
    return (j*a+b+min(j,0)*e,j*a+b+max(j,0)*e+f)

def baseline(n):
    # Exactly specified integer rounding of a rational approximation to li(n).
    if n<=1:return 0
    b=n.bit_length()
    M=4*(b+4)
    t,hi=log_interval(F(n),M)
    assert t>=F(1,2) and hi-t<=F(1,1000*n)
    logt,u=log_interval(t,M)
    L,U=log_interval(F(64),20)
    gamma=(sum(F(1,j) for j in range(1,65))-L-F(1,128))
    K=8*(b+2)
    term=F(1); S=F(0)
    for j in range(1,K+1):
        term*=t/j
        S+=term/j
    tail=2*F(b)**(K+1)/factorial(K+1)  # t<b, successive ratio <1/8
    assert F(1,128)+U-L+2*n*(hi-t)+u-logt+tail<F(1,16)
    value=gamma+logt+S+F(1,2)
    return value.numerator//value.denominator

def counts(N):
    p=bytearray([1])*(N+1);p[0]=p[1]=0
    for i in range(2,isqrt(N)+1):
        if p[i]:
            p[i*i:N+1:i]=bytes(1+(N-i*i)//i)
    S=[0]
    for i in range(1,N+1):
        S.append(S[-1]+p[i])
    return p,S

def select(count,a,b,k=1):
    # k-th marked event in (a,b], or None.
    base=count(a)
    target=base+k
    if count(b)<target:return None
    lo,hi=a+1,b
    while lo<hi:
        m=(lo+hi)//2
        if count(m)>=target:hi=m
        else:lo=m+1
    return lo

def main():
    p,P=counts(3000)
    beta=[baseline(n) for n in range(161)]
    Q=[P[n]-beta[n] for n in range(161)]
    assert all((Q[n]-Q[n-1]+beta[n]-beta[n-1])%2==p[n] for n in range(2,161))
    for n in (7,21,23,36,100):
        print('n, baseline, pi, exact residual:',n,beta[n],P[n],Q[n])
    assert [select(P.__getitem__,100,130,k) for k in range(1,8)]==[101,103,107,109,113,127,None]
    assert select(P.__getitem__,10**3,11**3-1)==1009
    A=lambda n:P[n]+P[n//7]-2
    Atoms={j for j in range(2,len(p)) if (p[j] and j not in (2,7))
           or (j%7==0 and j//7>=5 and j//7!=7 and p[j//7]) or j in (49,63,343)}
    assert all(A(n)-A(n-1)==(n in Atoms) for n in range(344,3001))
    print('atoms in (343,1000]:',A(1000)-A(343),'next:',select(A,343,1000))
    words=[[1,0,1,0]*8]+[[1,0,1,0]*k+[1,1,0,0]+[1,0,1,0]*(7-k) for k in range(8)]
    def pref(w):
        s=[0]
        for a in w:s.append(s[-1]+a)
        return s
    C=list(map(pref,words))
    assert all([j for j in range(33) if C[k+1][j]!=C[0][j]]==[4*k+2] for k in range(8))
    assert all(any(a and b for a,b in zip(w,w[1:]))==(k>0) for k,w in enumerate(words))
    print('adjacency adversary: 8 possible single-prefix defects in 32 bits')
if __name__=='__main__':
    main()
