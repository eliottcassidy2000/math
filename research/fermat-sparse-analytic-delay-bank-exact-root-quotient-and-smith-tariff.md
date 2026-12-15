# Sparse analytic delay banks recover exactly the exponent quotient

Extend the [analytic inversion criterion](https://github.com/eliottcassidy2000/math/blob/75338d0a3ec93846aa97136d98cf5e303f0c1f18/research/fermat-delayed-branch-invisibility-iff-inversion-symmetry.md) and the [symmetric-volume inverse-pair read](https://github.com/eliottcassidy2000/math/blob/682bdb00cd2b6d396cae7f74a7ccd1630ba9bcbf/research/fermat-normalized-volume-power-read-exact-inversion-quotient.md). Put z=log(m) at an odd prime; waiting multiplies z by an integer r>1. Let f(z)=Σ c_j z^(a_j) have s nonzero marked monomials, with distinct exponents a_j. Then the s consecutive reads f(z),f(rz),…,f(r^(s−1)z) recover all s monomial values over Q_p, and two nonzero parents are permanently indistinguishable iff their ratio in z coordinates is a root of unity whose order divides gcd(a_j). Repeated reads can lose a larger cyclic quotient than inversion, and a single new exponent can shrink it. There is also an exact finite-precision Smith tariff for this recovery.

## Read the actual monomial values

For x_j=r^(a_j), the read matrix has entry x_j^i in row i, column j. Its determinant is the Vandermonde product over the distinct x_j. Thus holding each c_j z^(a_j) is necessary and sufficient to predict the entire delay tape. Equality on all these monomials is exactly (w/z)^(a_j)=1 for every j. This argument does not need the coefficient roots of unity all to lie in Q_p: only the ratios that are actually in the field can occur.

## Exact precision tariff by greedy Newton ordering

Order the x_j by the following rule: at stage j choose an unused x minimizing Σ_(i<j) v_p(x−x_i). Denote the resulting minimum by b_j (b_0=0). Then the read matrix has Smith valuations exactly b_0,…,b_(s−1). To prove it, replace the polynomial row X^j by Π_(i<j)(X−x_i), an integral unimodular change. The new row vanishes on the already chosen columns. The greedy minimum makes every entry of row j divisible by p^(b_j), and the entry at column j has precisely that valuation. After factoring the row valuations the remaining matrix is upper triangular with unit diagonal, hence invertible integrally. Also b_(j+1)≥b_j because the extra factor has nonnegative valuation and the remaining candidate set only shrinks. This yields the full Smith list. With arbitrary monomial-value inputs, b_(s−1) is the sharp number of extra read digits needed to recover all monomial values to equal precision; this lower bound is for that linear register, not necessarily for a restricted parameter set. If r≡1 mod p the pair valuation is v_p(r−1)+v_p(a_i−a_j) by LTE; if p|r it is min(a_i,a_j)v_p(r) for nonnegative exponents. Thus the same physical row bank can be sharply more expensive for coalescing coefficient clocks.

## Two-term exact branch depth

Take f(z)=z^M(1+z^K), M,K positive, p∤M, and v_p(z)=e≥1. Its exact current-value branches are indexed by the M-th roots in the residue field, each a Hensel ball with derivative a unit after normalization. If f(z)=f(w), one extra read has difference
```
f(rz)−f(rw) = r^M(r^K−1)(z^(M+K)−w^(M+K)).
```
If the residue branch ratio w/z is a gcd(M,K)-th root, its Teichmüller lift η gives the exact companion ηz, by uniqueness in that ball, so it always ties. For any other branch the last factor has valuation exactly (M+K)e. Divide the delayed read by r^M p^(Me); then the first separating digit is 1+Ke+v_p(r^K−1). This is sharp for every pair of distinct quotient classes. At p=13, f=z¹²(1+z⁸) has twelve current-value branches and the delay reads exactly three classes of four, not six inverse-pairs. The missing part is the full μ₄ action. A third monomial of exponent congruent to 2 mod 4 can reduce that hidden quotient to inversion, and an odd exponent can remove it entirely, provided the leading exponent remains even.

This is a statement about named analytic observables and invertible p-adic row comparisons. It is not a Fermat-prime or global orientation test.
