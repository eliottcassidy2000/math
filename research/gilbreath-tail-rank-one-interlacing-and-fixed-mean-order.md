# Rank-one wheel tails and an order at fixed mean

This extends the [collision-free switch](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md) and the independent [Poisson-binomial proof](https://github.com/eliottcassidy2000/math/blob/592417764730d9f68a13ad95f8375a0f3c44922b/research/gilbreath-collision-free-tail-exact-poisson-binomial-law.md). The [marked-wheel atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/f3495de7a85a1b8dbfaa35c53445d6b811241d1d/abstract-concepts/marked-wheel-risk-and-extension-compatibility.md) explains why the collision-free hypothesis matters. All laws here concern uniform finite CRT, not actual primality.

## Same survivor mean does not imply the same clearance

A count step with loss probability js from j sites has 0 ≤ s ≤ 1/m. A prime step takes s=1/a; for comparison allow real s. Put t=-log(1-s), the log exposure, with m≥2. Consider two adjacent steps, starting at j. Their final mean is j(1-s1)(1-s2). Their probability of staying at j is
```
1 - j[1-(1-s1)(1-s2)] + j(j-1)s1*s2.
```
Fixing t1+t2 fixes the mean. Moving t1,t2 closer together increases s1*s2: that product is 1+exp(-t1-t2)-exp(-t1)-exp(-t2). The law is supported on j,j-1,j-2 when j≥2. Thus a gain d at j forces a gain d at j-2 and loss 2d at j-1. Every convex test weakly increases, strictly for a strictly convex test and j≥2 when balancing is strict. At j=0,1 the law does not change.

The remaining steps cannot undo the order. Write T_s for one step acting on test functions, Δ² for the forward second difference. For 0≤j≤m-2,
```
Δ²(T_s f)(j) = [1-(j+2)s] Δ²f(j) + js Δ²f(j-1),
```
omitting the second term at j=0. Both coefficients are nonnegative. Steps commute since T_s = I+sL with common L. Consequently, among equal-length tails with the same total log exposure and initial count, the one with the more balanced exposure vector in the majorization order has a larger count in **convex order**. This includes a larger probability of complete clearance, since the indicator of count zero is discrete convex. It also includes a larger variance, not a larger mean. Zero exposures permit padding. Intermediate balancing steps in the proof need not correspond to primes; the comparison applies when the two endpoint exposure lists do. This proves a sufficient comparison, not a total ranking of incomparable lists.

Exact example at m=2: denominators 2, 9 and 3, 3 both retain fraction 4/9. Complete clearance is twice the product of their two loss probabilities, namely 2/18 and 2/9 respectively. The more balanced pair clears more often. These are count kernels; no common marked geometry realizing both pairs is asserted.

## Spectral implementation

For an m-factor Bernoulli count (pad with zeros), let theta be its parameter vector, D=diag(theta), v_i=sqrt(theta_i), and P(x)=det(xI-D). Replace D by D-vv^T/a at each collision-free step and diagonalize again. The updated characteristic polynomial is
```
P_new(x)=(1-m/a)P(x)+(x/a)P'(x).
```
This follows by the rank-one determinant lemma and agrees with the update on every elementary symmetric function e_j, which multiplies it by 1-j/a. The matrix is D^(1/2)(I-11^T/a)D^(1/2), so it stays positive semidefinite and ≤D. Its eigenvalues are the next Bernoulli parameters; each interlaces the preceding ones. For a fixed starting count m, start from I_m. This is an exact implementation on the count surrogate, not a claim that named sites form a determinantal process.

Let u=product(1-1/a), v=product(1-2/a), D2=m(m-1)(u²-v). For 0<u<1, clearance divided by the binomial clearance is at most exp(-c(u) D2), with
```
c(u)=[log(1-u)+u/(1-u)]/u².
```
The Taylor gap of log(1-x) about u, divided by (x-u)², is the weighted integral of 1/(1-y)² along the segment from u to x. It is minimized at x=0, giving c(u); summing cancels the linear term. This improves the coefficient 1/2 in the earlier bound. For the leading 39-site cap-83 row, applying just its 253 collision-free primes through 2011 gives u=0.7197157456, D2=0.4951882481, bound 0.289729, and exact ratio about 0.0366119 (1.04706e-23 vs 2.85989e-22). Here the 29 active primes are **omitted**, so this is an isolated benchmark, not the full tail probability.

## A single collision can survive every later tail

Take one marked endpoint at 0 and unresolved half-offsets 1 and 6. At q=5 they occupy the same eligible residue, so the two live indicators are identical, each with survival 3/4. All later primes q≥7 see distinct live and endpoint residues. Conditional on the original two-site row, after q=5 and any finite bank of such later primes the ratio of joint survival to squared marginal survival is
```
(4/3) product_q [1-1/(q-2)^2] > 1.
```
Indeed the product is at least 1 minus the sum, and the sum is strictly below integral_4^infinity x^(-2) dx=1/4. Hence the count has variance strictly above the two-trial binomial with the same mean. Any two-factor Bernoulli count has variance at most that binomial variance. This is an actual small CRT counterexample to recovering a Poisson-binomial law merely by appending arbitrarily many collision-free primes after an unconditioned collision.

## Replay of the 39-site benchmark

```python
from math import prod
E = [0,30,62,99,137,167,215,245,275,305,335]
r = 69797929287393764063439298823113
P = [q for q in range(3,2012,2)
     if all(q%d for d in range(2,int(q**.5)+1))]
R = [x for x in range(1,335) if x not in E
     and all((r+2*x)%q for q in P if q<=83)]
A = [q-len(set(e%q for e in E)) for q in P if q>83
     and len({x%q for x in R})==len(R)
     and not ({x%q for x in R}&{e%q for e in E})]
m=len(R)
assert (m,len(A))==(39,253)
u=prod(1-1/a for a in A)
d=[0.]*m+[1.,0.]
for a in A:
    d=[d[j]*(1-j/a)+d[j+1]*(j+1)/a for j in range(m+1)]+[0.]
print(d[0],(1-u)**m,d[0]/(1-u)**m)
```
