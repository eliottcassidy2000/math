# A rational, unmarked prime-knot test for RH of 50.a3

Use the [unmarked quintic criterion](https://github.com/eliottcassidy2000/math/blob/7ef6a7d8e519f77fb53973f1680b2666925c61a0/research/hadamard_gilbreath_unmarked_mod_p_wheel_rh_sign_20261214.md) and the [rank-zero identification](https://github.com/eliottcassidy2000/math/blob/4385212b30b9a864cd44cb051e417a72addc934e/research/hadamard_gilbreath_quintic_wheel_rank_zero_abel_exponent_20261214.md). Let W_p be the number of missed residues of x^4(x+1) mod p and w_p=30 W_p-11p. Then **RH for the Bring elliptic quotient E=50.a3 is equivalent to**
```
   sum_{5<p<=X} w_p (X-p)/p >= 0
```
**at every sufficiently large prime X.** In particular the test needs no logarithms, no fractional powers, no branch reads and no extension fields. Each test can be made integral by multiplying by the product of the relevant primes. This does not establish that the signs are eventually positive.

### RH implies a positive log-log main term

First let
```
F(X)=sum_{5<p<=X} w_p (log p)/p * (X-p).
```
Under RH, the full prime-power version of F(X)/X for E is O(1): use the Mellin kernel X^u/[u(u+1)] against -L'/L(E,1+u). Shifting to Re(u)=-1/4 crosses the kernel pole at zero, but the logarithmic derivative has no pole there because E has analytic rank zero. The nontrivial zeros contribute an absolutely summable family X^(i gamma)/[(i gamma)(1+i gamma)]; there is a gap around gamma=0 and the terms are O(1/gamma^2). The new integral is O(X^(-1/4)). Bad primes and powers m>=3 contribute O(1) after weighting by 1/p^m. The square term gives -(1/2)log X+o(log X): its unweighted summatory function through t is -t/2+o(t) by Sato–Tate on a_p^2/p, so integrate it against 1/t-1/X. The bounded branch trace satisfies sum_{p<=t} d_p log p=o(t) by Chebotarev, so adding it is o(log X) in the same weighted statistic. Hence F(X)~(1/2)X log X.

Now put G(X)=sum_{5<p<=X} w_p (X-p)/p. For h(t)=(X-t)/log t, twice integrating against the piecewise linear F gives exactly
```
G(X)=F(X)/log X + int_{6}^{X} F(t) h''(t) dt,
h''(t)=2/(t log^2 t)+(X-t)/(t^2 log^2 t)+2(X-t)/(t^2 log^3 t).
```
The boundary at 6 vanishes. The middle term supplies (1/2)X log log X+o(X log log X); the other terms are O(X) or smaller because F(t)=O(t log t). Thus G(X)~(1/2)X log log X under RH.

### A negative singularity proves the converse

The Mellin transform of G(X)/X is
```
int_1^infty (G(X)/X) X^(-u-1) dX
  = [sum_{p>5} w_p / p^(1+u)] / [u(u+1)]
```
initially for Re(u)>1/2. In Re(u)>0 the prime sum is locally log L(E,1+u) plus a holomorphic function, since the prime powers of the logarithm and all bounded branch corrections converge absolutely there. A zero off the line on the right produces a logarithmic singularity; eventual nonnegativity would then require a real singularity at a strictly positive abscissa by Landau. The only possible real singularities there come from real zeros of L; along the real axis approaching such a zero from the right, log L tends to minus infinity. This is impossible for a transform of an eventually nonnegative function after discarding finitely much of its domain. The functional equation supplies the other half of RH. Finally G is affine between prime cutoffs, so checking only the knots is equivalent.
