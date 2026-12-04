
from fractions import Fraction as F
from math import isqrt
from collections import Counter
N=250000
isprime=bytearray(b'\1')*(N+1);isprime[:2]=b'\0\0'
for p in range(2,isqrt(N)+1):
 if isprime[p]:isprime[p*p:N+1:p]=b'\0'*((N-p*p)//p+1)
# Group tail primes into intervals with left endpoints.
B=Counter((p if p<500 else (p//100)*100) for p in range(3,N+1) if isprime[p] and p!=5)
U=10**8
k=F(293,5000)
# Fixed-point log enclosure, using the atanh series and truncating
# each intermediate product outward.
J=10**14
def ceildiv(a,b):return -((-a)//b)
def log_near(a,b):
 assert b<=a<=2*b
 z0=(a-b)*J//(a+b);z1=ceildiv((a-b)*J,a+b)
 s0=z0;s1=z1
 lo=hi=0
 for i in range(1,40,2):
  lo+=2*s0//i;hi+=ceildiv(2*s1,i)
  s0=s0*z0*z0//(J*J);s1=ceildiv(s1*z1*z1,J*J)
 # x<=1/3; true omitted tail <= (2/39)*(1/3)^39/(1-1/9)
 # Overestimating with +1 in units J is valid.
 return lo,hi+1
l2,u2=log_near(2,1)
def lf(q):
 a,b=q.numerator,q.denominator
 assert a>=b
 m=max(0,a.bit_length()-b.bit_length()-1)
 while a>=(b<<(m+1)):m+=1
 l,u=log_near(a,b<<m)
 return l+m*l2,u+m*u2
def root(p,e,b):
 m=p**e;target=U**b
 l=0;h=U
 while h-l>1:
  j=(l+h)//2
  if j**b*m>=target:h=j
  else:l=j
 return F(h,U)
def bound(p,two=False):
 x=root(p,7,128);y=root(p,135,256)
 l,_=lf(F(p))
 upper=0;f=F(1)
 for e in range(1,4 if two else 13):
  f+=2*(e+1)*x**(e//2)*(y if e%2 else 1)
  if not two:
   upper=max(upper,F(lf(f)[1])-k*e*l)
 if two:return lf(f)[1]
 inf=1+4*x/(1-x)**2+2*x/(1-x)+4*y/(1-x)**2
 return max(upper,F(lf(inf)[1])-13*k*l)
assert bound(N)==0 # every bound decreases beyond N
W=bound(2,True)+sum(B[p]*bound(p) for p in B)
print("log tail Euler factor <= ",float(W/J))
assert W<2852*J
