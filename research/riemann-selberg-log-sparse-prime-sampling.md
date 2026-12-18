# Log-sparse prime sampling in the Selberg reconstruction

Source: Bodi Shaibat, [Real degrees in the Selberg class, v1](https://hexagonmath.org/2612.03803v1),
especially §§3–5. The source is a proposed proof awaiting independent
verification. The estimate below is a modification of its prime-sampling
lemma, not an independent verification or announcement of nonintegral
Selberg degree.

Keep the source parameters h>17/30, rho=1-h, and all its strict real-dimension
inequalities. Let 0<=eta<=1. On each dyadic interval above Y, order the
primes and keep only every ceil((1+log X)^eta)-th one, with any fixed
starting residue on that dyadic interval. Write P_eta for the union.
Each sample cell I of length H comparable to X^h then has
N_eta(I) comparable to H/(log X)^(1+eta), uniformly in the choice of
starting residues. This uses [Guth–Maynard's prime count](https://annals.math.princeton.edu/2026/203-2/p06):
on any subinterval the retained count equals the full count divided by
the stride up to an additive error of one; an interval comparable in
scale can meet only O(1) dyadic intervals.

Assign weight nu_eta(p)=(1+log p)^(-(3-eta)) on retained primes and
zero on the others, and extend completely multiplicatively. The same
cell bound used in Shaibat's Lemma 3 survives:
```
sum_(n in I) nu_eta(n) << H/(log X)^4.
```
Proof. Retained primes give this by the stated count. For composites
with a prime factor p>=X^(1-delta), write n=qp, 1<q<=2X^delta. Choose
delta>0 small so that 1-rho/(1-delta)>17/30. The full short-interval
count applies on I/q, even if it crosses a dyadic boundary (use its
containing same-scale intervals for the upper bound), and retaining
ordinal residues gives
```
# retained p in I/q << H/(q (log X)^(1+eta)) + 1
                      << H/(q (log X)^(1+eta)).
```
The last domination is uniform since H/q grows by a fixed positive
power of X. Weighting by nu_eta(p) leaves H/(q log^4 X). The series
sum_q nu_eta(q)/q is uniformly bounded by the Euler product or by
sum_q 1/[q(1+log q)^(3-eta)], which converges.

For remaining composites, stop a product of prime factors the first
time it reaches X^(delta/2). This gives n=rs with both r,s>=X^(delta/2)
because every prime factor was smaller than X^(1-delta).
The inequality 1+log(rs) <= (1+log r)(1+log s) gives
nu_eta(n) <= [(1+log r)(1+log s)]^(-(3-eta))
             << (log X)^(-6+2eta).
For eta<=1 this is at most (log X)^(-4), and there are O(H) integers.
This proves the cell bound, including physical composite atoms.

Retain the continuous weight x^(2alpha)/(1+log x)^4 (using the paper's
convention below 1). The weighted total mass of a cell is still
O(X^(2alpha)H/log^4 X). Since
m(I)/N_eta(I) << X^(2alpha)/(log X)^(3-eta), the uniform mean
of the retained samples is still bounded in the modified Hilbert norm.
The input norm cost in the paper's Proposition 4 involves only the
continuous component, hence stays unchanged. For the coarse estimate
on output atoms one can again upper bound each weight by X^(2alpha)
and use the all-integer trace estimate (9). The small-difference
estimate uses unchanged m(I); the unit atom is unchanged. Thus the
same dyadic block bounds and reconstruction of the Gaussian differences
hold with the thinning. Likewise the ordered prime-factor tuple estimate
in Lemma 5 uses complete multiplicativity and so has the same constants.

There is an explicit price at a named prime. The mean of a single
prime's unit sequence equals 1/N_eta(I) on I, so its Hilbert norm is
sqrt(m(I))/N_eta(I) << p^(alpha-h/2)(log p)^(eta-1). At eta=1
there are about H/log^2 X samples, rather than H/log X, with the same
polynomial single-prime bound, but the original inverse-log gain is gone.
The arithmetic cell estimates, not a mere geometric cell picture,
are what let the space preserve composite values after thinning.

As a separate endpoint consequence, any resulting dual sequence c with
finite squared norm sum |c_p|^2/[p^(2alpha)nu_eta(p)] has an absolutely
convergent prime coefficient sum already at sigma=alpha+1/2:
Cauchy--Schwarz uses sum_p nu_eta(p)/p<infinity. With |c_p|<=1
the complete prime-power logarithm then converges absolutely there
as well. This statement about the norm is independent of whether the
rest of the proposed construction is correct.
