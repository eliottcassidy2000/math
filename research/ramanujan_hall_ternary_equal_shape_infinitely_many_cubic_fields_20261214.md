# Three equal-shape Hall rows realize infinitely many cubic fields

Three ordinary equal-shape ternary rows on three parents can have a cubic optimal physical proxy error, as independently exhibited in [the cubic-radius example](https://github.com/eliottcassidy2000/math/blob/85b788fa619f5201b4305b063dc6f920bafed16f/research/erdos600_hall_equal_shape_three_parent_cubic_radius_20261214.md). This note gives a uniform integer family on that same support and proves that its error values generate **infinitely many pairwise nonisomorphic cubic number fields**. It contrasts the ordinary two-parent degree loss, not the pointwise extremal assertion in Erdős #600.

## Family and exact optimizer

Fix integer K>=4. The three physical coefficient rows, with prescribed shape (1,1,1), are
```
(K,       1,    2K+2)
(2K+1,    K,       1)
(1,    2K+1,       K).
```
Let x be the unique real root of p(X)=X^3−X^2+3K^2 X−K^2. The derivative is positive everywhere and the signs at 0 and 1 differ, so x lies in (0,1). Define
```
A = [ 0 -K  K ;  K  0 -K ; -K K 1 ]
mu = ((K^2+Kx)/(K^2+x^2), (K^2−Kx)/(K^2+x^2), 1).
```
The characteristic polynomial of A is p. Direct substitution into the first two equations of A mu=x mu gives this vector; the third follows from p(x)=0 because the upper-left two-equation system is nonsingular. A transpose is conjugate to A by swapping the first two coordinates, so the same swap on mu gives a positive left eigenvector q. Each entry of either vector is between 12/17 and 5/4, because K>=4 and 0<x<1.

Choose row amplitude s_i=K mu_i, indexing cyclically modulo three. Each row preserves its diagonal incidence, increases the next incidence from 1, and decreases the last from its original value at least 2K+1. These signs hold since every K mu_i/mu_j lies between 48K/85 and 85K/48. Thus its physical column errors, multiplied coordinatewise by mu, equal (2K I+A)mu, so all three errors are 2K+x.

## Global lower certificate

For any trial gauge m and any positive row amplitude s_i, the q-weighted scaled error on row i is at least
```
q_i |s_i−K m_i|
 + q_(i+1)(s_i−m_(i+1))
 + q_(i+2)(c_i m_(i+2)−s_i),
```
where c_i is the large physical coefficient of row i. Since q_i >= |q_(i+1)−q_(i+2)| by the common bounds above, this expression is at least its value with s_i replaced by K m_i. Summing gives q^T(2K I+A)m=(2K+x)q^T m. If every physical column error is at most eta, the same weighted sum is at most eta q^T m. Thus the displayed proxy attains the global optimum. The signed pair at a row may cancel at its anchor; this is the mechanism absent from the two-parent price-tie rule.

## Infinitely many fields, not just a cubic example

The polynomial p is monic with a unique real root strictly between 0 and 1; any rational root would be an integer, so p is irreducible. Its discriminant, by expanding the cubic discriminant, is
```
−4 K^2 F(K),  where F(T)=27T^4−9T^2+1.
```
For any finite set of prohibited primes (include 2 and 3), take a large K0 divisible by their product. Then F(K0)>1 and is 1 modulo every prohibited prime. A prime ell dividing F(K0) is new. For ell>3 all roots of F modulo ell are simple: its derivative is 18T(6T^2−1), and at the possible critical points F is 1 or 1/4. Among lifts K=K0+t ell modulo ell^2 all but one have ell-adic valuation exactly one. Choose such a lift with K>=4. Hence ell has odd valuation in the polynomial discriminant; it also has odd valuation in the number field discriminant since the index square cannot change parity. Iterating with all previously seen field discriminant primes prohibited gives pairwise different field discriminants. The physical error 2K+x generates the same field as x.

**Scope.** The fields arise from an optimization parameter on a fixed three-column incidence pattern. They do not come from the algebraic degree of fixed-matrix leakage or a claim about elliptic curves, Collatz convergence, or #600 itself.