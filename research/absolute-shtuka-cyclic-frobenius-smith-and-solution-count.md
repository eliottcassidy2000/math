# Frobenius equations reduce to the Smith data of one cyclic return

The [optimal unramified tower](https://github.com/eliottcassidy2000/math/blob/518eb261ba59b48b3d125ad484274685599682c8/research/absolute-shtuka-optimal-unramified-tower-and-frobenius-orbits.md) treats an individual scalar equation. Here is a finite-level solution count for arbitrary constant matrices, with the actual inhomogeneous vector retained.

Let O be the integers of the unramified extension of Q_p of degree e, with Frobenius σ, and let A be an r-by-r matrix over Z_p. For Az−σ(z)=c modulo p^k, choose an integral normal basis θ_i=σ^i θ indexed modulo e, writing c_i for its vector coefficients. Such a basis comes from lifting a finite-field normal basis: the conjugates are a basis modulo p and hence integrally. Normalize its generator so the sum of the basis vectors is 1; the trace is a unit since the sum of a basis modulo p cannot vanish.

The coordinate equations are Az_i−z_(i−1)=c_i. Starting at z_0, solve backwards around the cycle (no division by A) to obtain the exact reduced equation
```
(A^e−I) z_0 = C,     C = Σ_(i=0)^(e−1) A^(e−1−i)c_(-i).
```
Every solution of the reduced equation gives exactly one full tuple by the same backwards recurrence. In particular the coefficient operator has the same Smith cokernel as A^e−I: eliminate e−1 block variables using their coefficient −I. The ordered forcing C is the datum the return matrix by itself does not retain.

If the Smith valuations of A^e−I are s_i (allow infinity) and C' is C after the corresponding left Smith operation, the equation is solvable iff C'_i≡0 mod p^min(k,s_i) for every i. When solvable the count is p^Σ min(k,s_i). For constant c in Z_p^r, the normalization of the trace gives c_i=c and C=(I+A+…+A^(e−1))c. For a tower the count must still be supplemented with compatible transition maps; a count alone does not assert descent.

For example with r=1, a≠1, h=v_p(a−1) finite, and u=v_p(c)<h, put w=v_p(a^e−1). If w is finite then v_p(C)=u+w−h, so solvability is equivalent to w≥k+h−u. If w=∞ then the geometric sum vanishes and solvability again holds, interpreting the inequality in the extended sense. In either case a solvable precision has exactly p^k solutions. For a=1 the exact test is v_p(e c)≥k, again with p^k solutions when it passes. Setting a=1+p^h and c=p^(h−1) recovers the scalar count in the earlier tower in the regime where k≥h−1. The general matrix test works without reducing the named return to its determinant or replacing c by its valuation.

This is a local linear Frobenius model over unramified p-adic integers. It neither constructs an absolute shtuka nor supplies a global height inequality.
