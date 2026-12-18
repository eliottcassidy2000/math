# Stretched-log thinning with unchanged Selberg exponents

Follow-up to the [log-sparse sampling check](https://github.com/eliottcassidy2000/math/blob/9c8fa4620344db50aa4a0937dc22de06a4836c2a/research/riemann-selberg-log-sparse-prime-sampling.md)
for [Shaibat's Selberg preprint](https://hexagonmath.org/2612.03803v1).
Changing the continuous weight as well as the prime weights permits
more than any fixed logarithmic thinning. This concerns the estimates
in the proposed construction, not a certification of its degree claim.

Fix 0<theta<1 and let f(x)=(log x)^theta for x>=2. Retain every
ceil(exp(f(X)))-th prime on a dyadic block of scale X. The phase is
arbitrary separately on each dyadic block. By the same short-interval
prime estimate, each H-asymptotic-to-X^h cell has
`N(I) ~ H exp(-f(X))/log X` up to constant factors. Use completely
multiplicative weights with nu(p)=exp(-K f(p)) on retained primes, zero
otherwise, and continuous weight x^(2alpha) exp(-(K+1) f(x))/log x
above 2, with any bounded positive modification below 2 (use x^(2alpha)
near zero). On comparable scales all the new weight factors are
comparable uniformly. The required cell mass estimate is
```
sum_(n in I) nu(n) << H exp(-(K+1) f(X))/log X.
```

Fix the small delta of the original proof. A composite with a factor
p>=X^(1-delta) has n=qp. After division the retained count on I/q is
bounded by H exp(-f(p))/(q log X), uniformly if p is replaced on the
right by the comparable left endpoint of I/q. The additive discrepancy
of at most O(1) from selecting an ordinal residue is negligible because
H/q is polynomially large and exp(f(p)) is subpolynomial. Choose C<1 so
that
```
1-(1-t)^theta <= C t^theta       (0<=t<=2delta).
```
This is possible, shrinking delta if necessary. Choose K so large that
c=K-(K+1)C>0. By concavity and complete multiplicativity
nu(q)<=exp(-K f(q)); with t=log q/log n the stronger inequality is
```
(K+1) f(p)+K f(q) >= (K+1) f(n)+c f(q).
```
The leftover factor exp(-c f(q))/q is summable, proving the large-prime
part of the cell mass.

For the other composites split n=rs as in the source, with both factors
>=X^(delta/2). The normalized log fraction lambda=log r/log n lies
within [delta/3,1-delta/3] for all large X. On this interval the
strictly concave power makes lambda^theta+(1-lambda)^theta>=1+epsilon
for fixed epsilon>0. Increase K so that K epsilon>1. Then
nu(n) <= exp(-K(f(r)+f(s))) <= exp(-(K+1+c') f(n)) for some c'>0,
and this extra stretched-log factor absorbs the one log in the desired
cell estimate. The prime part follows directly from the count.
This supplies the original arithmetic input even for this thinner bank.

For the operator part, m(I)/N(I) << X^(2alpha) exp(-K f(X)), matching
the sample norm. The bound for a single sampled prime is now
```
sqrt(m(I))/N(I) << X^(alpha-h/2) sqrt(log X) exp(-(K-1) f(X)/2).
```
The small-error estimate uses the cell mass upper bound as before; the
coarse estimate may still discard the density weights and use the
unweighted integer trace bound. The continuous input now costs
Z^(-alpha) sqrt(log Z) exp((K+1) f(Z)/2).
The strict polynomial exponents of the original estimates are unchanged:
at a dyadic distance j from a split point, the loss relative to the
weight at the split is at most (1+j)^O(1) exp(O(j^theta)), by concavity.
Geometric tails absorb that factor. At the split the subpower loss
is absorbed by the strictly negative powers in M and X (and the
corresponding small-output and unit-coordinate estimates).
The trace norm and the ordered-prime-products contraction use the same
algebra as before, so this thinning does not prevent their bounds.
No endpoint assertion at d=60/13 is made, and the source's proposed
existence proof still needs independent checking.
