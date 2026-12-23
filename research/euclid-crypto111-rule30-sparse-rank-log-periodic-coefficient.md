# Sparse Rule30 rank has a genuine log-periodic coefficient (111)

Manifest only: 000111-even-mansour-grover-optimal, tree d128c5fb6afa8d2e417f15f7d630e37b8ab787d2. Independent pure mathematics, not an analysis of the source's cryptographic subject or stationary-center Rule30.

The exact limiting mean rank per final leaf, rho(p), proved in [110](https://github.com/eliottcassidy2000/math/commit/9f046c2567a40d96c7d803e76984d4de0bbc4ea4), does NOT have a single first-order slope as p→0. Its slope oscillates with a persistent dyadic phase. This is a sequential limit: first tree depth tends to infinity at fixed p, then p tends to zero.

Define f(x)=2x²-x⁴, H(x)=sum_(j>=1)4^-j [f^(j-1)(x)]^4, x=-log(1-p), and g(y)=H(1-exp(-y))/y. Then after changing indices a=h+2j in the exact mean,
 rho(p)/x=sum_(h>=0) g(2^h x).
For y sufficiently small, f iterates decrease because 1-exp(-y)<tau, so H(1-exp(-y))<=y^4/3 and g(y)<=y³/3. At infinity g(y)<=1/(3y). Hence
 P(a)=sum_(k in Z) g(2^k a)
is continuous, uniformly convergent for a∈[1,2], and P(2a)=P(a). With a=2^ceil(log2(1/x))*x ∈[1,2), shifting the index gives
 rho(p)=x P(a)+O(x⁴),
uniformly in phase. The missing negative indices are bounded by the geometric y³ sum. Since x/p→1, the cluster set of rho(p)/p is exactly P([1,2]), an interval. Compare this to the sharp golden top-motif threshold, a different observable.

## Rigorous nonconstancy
It is not enough to draw an oscillatory floating-point plot. Exact rational intervals give
 0.33588 < P(1) < 0.33590,
 0.33689 < P(5/4) < 0.33692.
Therefore no single sparse linear coefficient exists; the limit along p_n=1-exp(-2^-n) differs from the limit along p_n=1-exp(-(5/4)2^-n). The practical oscillation is small but mathematically strict.

Certificate uses 100-bit outward dyadic rounding. For exp(-y), reduce y to [0,1], use the alternating degree 30 and 31 Taylor bounds, then square to reconstruct the original exponent. f monotone on [0,1]. Truncate the j sum at 24 with error <=1/(3*4^24). Use k=-12,...,16, lower tail <= (a*2^-13)^3*8/21, upper tail <=1/(3*a*2^16). These inequalities enclose both phases without relying on transcendental numerical routines.

```python
from fractions import Fraction as Q
from math import factorial
B=1<<100
def lo(x):return Q(x.numerator*B//x.denominator,B)
def hi(x):return -lo(-x)
def expneg(y):
 s=0
 while y>1:y/=2;s+=1
 # alternating series at y<=1
 a=sum(((-y)**i/Q(factorial(i)) for i in range(31)),Q(0))
 z=(-y)**31/Q(factorial(31))
 L,U=lo(a+z),hi(a)
 for _ in range(s):L,U=lo(L*L),hi(U*U)
 return L,U
def H(y):
 L,U=expneg(y);l,u=1-U,1-L;A=C=Q(0)
 for j in range(1,25):
  A+=lo(l**4)/4**j;C+=hi(u**4)/4**j
  l=max(Q(0),lo(2*l*l-l**4));u=min(Q(1),hi(2*u*u-u**4))
 return A,C+Q(1,3*4**24)
def P(a):
 L=U=Q(0)
 for k in range(-12,17):
  y=a*Q(2)**k;l,u=H(y);L+=l/y;U+=u/y
 # lower tail y<=a*2^-13, H<=y^4/3; upper tail H<=1/3
 U+=(a*Q(2)**-13)**3*Q(8,21)+Q(1,3)/(a*2**16)
 return L,U
for a in [Q(1),Q(5,4)]:
 L,U=P(a);print(a,float(L),float(U))
l1,u1=P(Q(1));l2,u2=P(Q(5,4))
assert Q(33588,100000)<l1<u1<Q(33590,100000)
assert Q(33689,100000)<l2<u2<Q(33692,100000)
assert u1<l2
```

Archive crosslinks: [Erdős #25 geometric Abel phase alias](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-geometric-abel-phases-and-log-periodic-aliases.md) distinguishes sampling phase from continuum averages; [nondiagonal jet log-period window](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-nondiagonal-jet-log-period-window.md) retains integer precision, not an averaged scalar; [dyadic repetition bilateral toll](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dyadic-repetition-bilateral-toll-wheel-phases.md) displaces an exact boundary toll without changing magnitude. Parmenides's peer labeled/unlabeled square-margin extreme deviations have a lattice-Poisson phase, a related reason not to replace dyadic lattice scales by an integral prematurely. This result is a literal random-topology rank oscillation, not evidence of a corresponding prime distribution.
