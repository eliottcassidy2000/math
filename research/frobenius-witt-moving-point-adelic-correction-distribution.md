# Arithmetic distribution of the split-Witt correction along a moving integer mark

In the [sharp moving point law](https://github.com/eliottcassidy2000/math/blob/9e123e705a03aadeff5b9c7c351bf21ec5681bb2/research/frobenius-witt-moving-point-sharp-adelic-ray.md), put W(N)=Q(N)^delta U(lambda(N)), with Q(N)=prod_(j=0)^(g−3)(N−j) and N>g. The multiplicative correction does not merely have subpower size: it has a limiting distribution and all fixed real moments converge to the moments of an actual independent *local* random product. This does not assume that the shifted integers Q(N) have independent prime factors at growing moduli.

Write m=g−2, and for each prime use the positive local weight W_p(x)=p^(delta v_p(Q(x))) U_p(x) on x in Z_p away from anchors. At any sufficiently large p it equals one off the m residue roots and, at depth c>=1, equals a_p+b_p p^(−c) from the exact single-pair calculation. Uniformly in c>=1, this is 1+p^−1+O_g(p^−2). At the finitely many remaining primes W_p is bounded above and away from zero uniformly, by the fixed-anchor tree estimate and the charge of the sole arbitrarily deep pair. It is continuous away from the finitely many actual anchor points: on any compact neighborhood avoiding the anchors, all collision depths truncate at a uniform level, and the exact finite threshold/primitive ray formulas depend only on their named pair valuations. Values assigned at the anchors themselves are irrelevant to Haar integration.

Let Z_p be independent Haar scalars at the primes, and define W_* = prod_p W_p(Z_p). Then
```
W(N), averaged uniformly over g<N<=X, converges in distribution to W_*,
and  lim_(X→∞) (1/X) sum_(g<N<=X) W(N)^z = prod_p E[W_p(Z_p)^z]
for every fixed real z.
```
The product defining W_* converges almost surely to a positive value because E sum_p |log W_p(Z_p)| converges: a good prime differs from one with probability m/p, and its logarithm is O_g(1/p) when it does. The same estimates give an absolutely convergent moment product. In particular the mean good factor is explicitly
```
1 + (m/p)(a_p−1) + m b_p/[p(p+1)],
```
because Pr(v_p(Q)=c)=m(1−p^−1)p^−c for c>=1 at such primes.

## The arithmetic tail estimate

For fixed z, at a good place write W_p(N)^z=1+u_p(N) with |u_p(N)|<=C_(g,z) 1_(p|Q(N))/p. The product of the finitely many bad-place weights to power z is uniformly bounded. Expanding the good-place product, the absolute error after truncating at Y is bounded, apart from that fixed constant, by
```
sum_(squarefree D|Q(N), with a prime factor >Y) C_(g,z)^omega(D)/D .
```
Use only good primes in D. The number of roots of Q modulo D is at most m^omega(D), by CRT. Over N<=X the corresponding proportion is at most m^omega(D)(1/D+1/X). Also Q(N)<=X^m. The mean tail is therefore bounded by the sum of CK^omega(D)/D² over squarefree D with some p>Y (tending to zero by absolute convergence), plus
```
(1/X) sum_(D<=X^m, squarefree) K^omega(D)/D = o(1).
```
For the last estimate choose an integer r>=K and use r^omega(D)=tau_r(D) on squarefree D; the sum of tau_r(D)/D is bounded by (1+log X^m)^r through the ordered-product definition. This establishes the moment limits via finite CRT and a uniform mean tail. It is the common root restriction p|Q(N), not marginal residue heuristics, that makes the absolute convergence work.

For convergence in distribution it also suffices to compare log W(N) with log of its fixed-prime truncation. The mean tail is O(sum_(p>Y)p^−2+X^−1 sum_(p<=X)p^−1), since each prime divisor of the factors N−j is <=X. A harmonic bound suffices for the latter sum. Finite CRT gives the finite-prime joint laws, including the bounded almost-everywhere continuous small factors. The independent limit has its own absolutely integrable log tail. This proves the convergence of the laws without using determinacy of real moments.

This is an explicit arithmetic average within one split rational family, with the local named pair as the sufficient correction. It neither treats concurrent moving marks nor proves a height inequality for general shtuka data.
