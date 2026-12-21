# Randomized minimax uses every torsion order on a prime-power clock

The [prime-square mixture](https://github.com/eliottcassidy2000/math/blob/ef3b7f8e8864bf1c1e3f36b34994fe1cb71599ba/research/arithmetic-tensor-prime-square-randomized-minimax.md) extends to C_(p^r), for odd p and every integral mass m>=3. Under unit symmetrization the optimal randomized one-outlier distribution is unique and uses **every** separation order p,p²,...,p^r. Its value is an explicit renewal normalizer. As r grows, the value decreases geometrically to ln(m/(m−1)).

Use the same primitive mean costs c_j from the prime-square calculation, put t=m−1, and define
```
c_j = ln(t+1) − ln((t^(p^j)+1)/(t^(p^(j−1))+1))/phi(p^j),
c_infty = ln((t+1)/t),
a_j = (c_j−c_(j+1))/c_1  (j>=1),
u_0 = 1,
u_k = sum_{j=1}^k a_j u_(k−j).
```
Then set S_r=u_0+...+u_(r−1). The optimal value and probabilities are
```
V_r = c_1/S_r,
Pr(separation order p^(r−k)) = u_k/S_r for 0<=k<=r−1.
```

## Both sides of the minimax certificate

Order the failure budgets by frequency valuation i=0,...,r−1, and order separation orders increasingly. An order-p^j separation has cost c_(j−i) when j>i and zero otherwise: a uniformly distributed primitive root of order p^j maps to a uniformly distributed primitive root of order p^(j−i), or to the trivial character. Reversing the separation order makes the joint action-cost matrix a *symmetric Hankel triangle*. In zero-based coordinates i,k its entry is c_(r−i−k) when i+k<r, and zero otherwise.

Reading the putative equalizing equations from bottom row to top gives, at row length ell,
```
c_ell u_0+c_(ell−1)u_1+...+c_1 u_(ell−1)=c_1.
```
At ell=1 this is u_0=1; subtracting consecutive equations gives exactly the renewal recursion. All a_j are strictly positive by the decreasing primitive-mean calculation at t>=2, so every u_k is positive. Normalize by S_r. Every frequency class now pays V_r. Because the cost matrix is symmetric in this ordering, the same probability vector used on frequency valuations gives expected payoff V_r against every separation order. This is an exact matching dual certificate. Strict positivity of that dual forces every row tight at any optimum; the triangular equations then give uniqueness among the symmetrized one-outlier distributions. The same all-mass scalarization result cited in the prime-square note allows one-outliers in the randomized problem without changing its value. This does not assert uniqueness among unsymmetrized distributions of arbitrary split shapes.

At mass two all c_j=ln 2; the recursion reduces to u_0=1, all later u_k=0, and the pure largest order suffices, as before.

## The large-r tail

At m>=3 let D(z)=sum_{j>=1} a_j z^j. Its coefficients decay superexponentially: the positive primitive-mean correction to c_infty is bounded by ln(1+t^(-p^(j−1)))/phi(p^j). Thus D is entire, with D(1)=1−c_infty/c_1<1. It has a unique real R>1 with D(R)=1. There are no other roots of 1−D on |z|<=R: inside this follows by positivity, and equality on the circle would force every nonzero term a_j z^j to have common positive argument, hence z=R. The root at R is simple since D'(R)>0. The renewal series is 1/(1−D(z)); extracting this pole gives
```
u_k ~ R^(-k)/(R D'(R)),
V_r−c_infty ~ (c_infty²/c_1) · R^(-r)/((R−1)D'(R)).
```
The limiting normalizer is 1/(1−D(1))=c_1/c_infty. This gives the exact exponential tail, not only a lower limit for the minimax budget. The measure remains a mixture over alternative marked integral defects, not a single deterministic tensor or a statement about actual primes.
