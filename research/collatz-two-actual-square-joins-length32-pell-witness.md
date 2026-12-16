# An actual surviving pair of square-marked Collatz joins at length 32

**Proved.** On the same positive seed of the form \(8^7m-5\), \(m\equiv1\pmod8\), two strictly smaller seeds join the first and second rising shortcut landings by separate **32-step** paths. Both incoming edges are fresh and both raw sums (rival seed plus actual landing) are exact integer squares. This is an existence result, not merely compatibility of ternary cylinders or local squares. The two shared-cylinder candidates at horizon 31 surviving the small local sieve are not decided here, so the minimum is 31 or 32 by the [length-30 exclusion](https://github.com/eliottcassidy2000/math/blob/d5617e26589a2694771330b2eb8ba3ec40f7690d/research/collatz-shared-seed-two-raw-square-joins-ternary-separation.md).

## Exact integer parameter, written in compressed form

Use the shortcut map \(T(n)=n/2\) on even integers and \(T(n)=(3n+1)/2\) on odd integers. Define the integer pair
```
(x,y) = [[5,4],[6,5]]^1396758314638357 · (2,1).
a = (x² - 60586259651158916) / 123776599580475392
B = 28633905319903232 + 58498535041007616 a
n = B-5
z₁ = 17635401671304075 + 36028797018963968 a
z₂ = 26453102506956107 + 54043195528445952 a
```
Writing the seed this way specifies a single exact positive integer, without expanding its decimal digits. The matrix preserves \(3x^2-2y^2=10\). Repeated squaring gives \(x\equiv42399769442306078\) modulo \(123776599580475392\); this residue squared is congruent to \(60586259651158916\). Therefore \(a\) is an integer; it is positive since \(x\ge2\cdot5^{13}\). Adding any nonnegative multiple of \(15472074946510848\) to the exponent preserves that congruence and yields more examples.

The two landings are \(3B/2-7\) and \(9B/4-10\). The differences \(n-z_i\) have positive coefficients and positive constants in \(a\). Read the following tapes backward from their respective landings, where 0 means \(x\mapsto2x\) and 1 means \(x\mapsto(2x-1)/3\):
```
00100011011011011111111111001011
00001011111111101111111100001011
```
Every division is integral on the full parameter ray. Every inverse step has the indicated forward parity and both first inverse steps are even, unlike the original seed's two odd incoming edges. Comparing the integer affine forms for every vertex on all three paths shows there are **no earlier intersections** for any integer \(a\ge0\). At the two marked meetings the raw sums are \(123776599580475392a+60586259651158916=x^2\) and \(185664899370713088a+90879389476738369=y^2\). The second follows from the first and the exact preserved norm.

## Search and provenance

I reproduced the prior length-30 counts with an integer affine inverse-tree compiler. At horizon 31 there were three compatible tape pairs (all in lane 2), one already vetoed mod 3. At horizon 32 there were 18 additional compatible pairs: three in lane 0 and 15 in lane 2. The decisive candidate had the same length 32 and the same odd count 21 in both words, so its two raw increments were in the ratio 2:3. Rather than solve a huge generic Pell equation, I used that smaller ratio to find the norm-10 orbit modulo the factors of the marked increment, then verified the resulting exponent directly. See the [joint Pell reduction](https://github.com/eliottcassidy2000/math/blob/4ff009760985a35a2d2fb0b63c054d0370088ecf/research/collatz-simultaneous-raw-square-joins-pell-test.md). This says nothing about first descent or the general Collatz conjecture.

## Self-contained proof replay (Python 3)

This uses exact modular matrix powering and affine equality tests, so it checks the first two meetings without expanding the witness. The search is not needed to trust the positive result.

```python
from fractions import Fraction
from math import gcd
u0=28633905319903232
Q=58498535041007616
A,C=123776599580475392,60586259651158916
E,D=185664899370713088,90879389476738369
t=1396758314638357
period=15472074946510848
w=("00100011011011011111111111001011","00001011111111101111111100001011")
def mm(a,b,m):
 return tuple(sum(a[i*2+k]*b[k*2+j] for k in range(2))%m for i in range(2) for j in range(2))
def mat(n,m):
 R,T=(1,0,0,1),(5,4,6,5)
 while n:
  if n&1:R=mm(R,T,m)
  T=mm(T,T,m);n//=2
 return R
def img(T):return (2*T[0]+T[1],2*T[2]+T[3])
X,Y=img(mat(t,A));assert (X*X-C)%A==0
p=img(mat(period,A));assert (p[0]%A,p[1]%A)==(2,1)
print('root remainders',X%A,Y%A, 'lower growth proof', (2*5**13)**2>C)
assert 3*A==2*E and 3*C-2*D==10
assert u0%2**24==2**21 and Q%2**24==0
I=(Q,u0)
N=(Q,u0-5)
def forward_odd(i):
 a,b=i;assert a%2==0 and b%2==1
 assert (3*a)%2==0 and (3*b+1)%2==0
 return 3*a//2,(3*b+1)//2
L1=forward_odd(N);L2=forward_odd(L1)
assert L1==(3*Q//2,3*u0//2-7)
assert L2==(9*Q//4,9*u0//4-10)
def reverse(W,L):
 seq=[L]
 for ch in W:
  a,b=seq[-1]
  if ch=='0': q=(2*a,2*b)
  else:
   assert 2*a%3==(2*b-1)%3==0
   q=(2*a//3,(2*b-1)//3)
  assert q[0]%2==0 and q[1]%2==int(ch)
  assert q[0]>0 and q[1]>0
  seq.append(q)
 return list(reversed(seq))
arm=[reverse(w[0],L1),reverse(w[1],L2)]
assert tuple(x+y for x,y in zip(arm[0][0],L1))==(A,C)
assert tuple(x+y for x,y in zip(arm[1][0],L2))==(E,D)
for R in arm:assert R[0][0]<N[0] and R[0][1]<N[1]
def meeting(x,y):
 a=x[0]-y[0];b=y[1]-x[1]
 if a==0:return b==0
 r=Fraction(b,a)
 return r>=0 and r.denominator==1
seqs=[[N,L1,L2],*arm]
seen=[]
for i,P in enumerate(seqs):
 for a,x in enumerate(P):
  for j,b,y in seen:
   if meeting(x,y):
    assert x==y
    print('intersection',i,a,j,b,x)
  seen.append((i,a,x))
print('endpoints',N,L1,L2,arm[0][0],arm[1][0],sep='\n')

```
