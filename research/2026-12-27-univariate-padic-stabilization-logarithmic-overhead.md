# Logarithmic overhead for univariate p-adic stabilization

The [constant-derivative-valuation univariate improvement](https://github.com/eliottcassidy2000/math/commit/7b2a8936a940a8f0f40d82abfb6dcbdb96c54d47)
can be sharpened from about 3L/2 to L+O(log L), using falling-factorial
coefficients instead of only the quadratic jet.

**Theorem.** Let f in Z_p[X] and suppose v_p(f'(x))=L constantly
on Z_p, L>=1. Let N be the least positive integer with v_p(N!)>=L,
and t=ceil(log_p N). Put nu=v_p(2). Then the full target fiber
histogram stabilizes by

    K <= L+t+1+nu <= L+ceil(log_p(pL))+1+nu.

One may take the minimum with the earlier 2L+1 and quadratic-jet
bounds. No bound on polynomial degree is needed. This is a
univariate improvement, not asserted for arbitrary determinant
valuation in higher dimensions.

## Falling-factorial divisibility lemma

Let g in Z_p[X] have g(Z_p) subset p^L Z_p, and fix any x in Z_p.
Expand the translated polynomial in integral falling-factorial basis

    g(x+y)=sum_{n>=0} a_n (y)_n,
    (y)_n=y(y-1)...(y-n+1).

The basis change is integral, and the nth forward difference at
y=0 is n! a_n. Since all values g(x+j) are divisible by p^L,
     
    v_p(a_n) >= max(0, L-v_p(n!)).

We claim g(x+p^t h) belongs to p^L Z_p[h] as a FORMAL polynomial,
not merely as a function of integral h, for t=ceil(log_p N).

For 1<=n<=N, every integer i=1,...,n-1 has v_p(i)<=t.
The Gauss coefficient valuation of (p^t h)_n is
t+v_p((n-1)!), since each factor has Gauss valuation
min(t,v_p(i)) and Gauss valuations add under multiplication.
Multiplying by a_n gives valuation at least
L+t-v_p(n)>=L. The n=0 term is g(x), divisible by p^L.
For n>N, use the first N of its factors: their Gauss valuation
is t+v_p((N-1)!)>=v_p(N!)>=L, and all additional factors and
a_n are integral. Thus every term is p^L-divisible coefficientwise,
proving the claim. Finally N<=p L because v_p((pL)!)>=L.

This is the exact finite-difference analogue of a marked observation:
integer-valued divisibility is lifted to coefficient divisibility
only after the required source refinement. It does not mistake
mod-p pointwise agreement for polynomial agreement.

## Integrate on a slightly finer ball

Apply the lemma to g=f'. Write

    f'(x+p^t h)=p^L sum_j d_j h^j,    d_j in Z_p, d_0 unit.

Let r=t+1+nu. Termwise integration now gives

    f(x+p^r h)-f(x)
      = p^(L+r) sum_{j>=0} d_j p^((1+nu)j) h^(j+1)/(j+1).

The coefficient for j=0 is the unit d_0.
For j>=1, valuation (1+nu)j-v_p(j+1)>=1:
for odd p, v_p(j+1)<=j-1, and for p=2, v_2(j+1)<=j.
Thus the normalized polynomial is d_0 h+p times an integral
polynomial, a bijective isometry Z_p->Z_p by contraction.

Hence every named source ball x+p^r Z_p maps exactly onto the
coset f(x)+p^(L+r) Z_p. At any k>=L+r and any compatible target
residue, each such ball contributes exactly p^L congruence
preimages and one physical p-adic preimage. The full weighted
fiber roster, image density and histogram therefore stabilize
at precision L+r as stated.

The proof uses only constant physical derivative valuation, not
constant derivative as a polynomial. For L=0 the direct unit
derivative theorem gives stabilization by 1. At small L use the
earlier sharper bounds (e.g. odd p,L=1 requires only precision 2).
As L grows this removes asymptotically almost half the digits
from the isotropic bound. Whether logarithmic overhead is
necessary in full generality remains open here.
