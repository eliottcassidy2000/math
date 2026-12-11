# Roth's cusp test in a fixed field and with fixed finite elliptic reductions

2026-12-11. Strengthens the [three-cuff Legendre/Roth tests](kaczynski_three_cuff_legendre_roth_marked_height_tests_20261211.md) and the [marked elliptic comparison](https://github.com/eliottcassidy2000/math/commit/7033093e827b919f419af5bcad42a2a8b88edeb7). The new separation holds inside a single number field, not just when the field is allowed to vary. Roth's theorem itself is [classical](https://doi.org/10.1112/S0025579300000644); this is a target identity and a limitation on a proposed proof route, not an effective Roth proof.

## Exact continuous-to-discrete cusp slope

For a real irrational alpha define the determinant-one lattice
```
Λ_alpha(t) = {(e^t(p−alpha q), e^(−t)q) : (p,q) in Z²},
m_alpha(t) = shortest nonzero sup-norm vector length.
```
If μ(alpha) is its irrationality exponent (possibly infinity), then
```
limsup_(t→∞) [−log m_alpha(t)]/t = 1−2/μ(alpha).
```
For a good rational p/q, balance the two coordinates at t=(1/2)log(q/|p−alpha q|). At that time the vector norm is sqrt(q|p−alpha q|), producing the stated lower slope from any approximation exponent below μ. Conversely if a vector has size ≤e^(−ct), 0<c<1, then |q|≤e^((1−c)t), |p−alpha q|≤e^(−(1+c)t), and it yields a rational approximation of exponent at least 2/(1−c). Reduction to lowest terms preserves the inequality; the reduced denominators must grow on any sequence of such times because alpha is irrational. A vector with q=0 cannot be the short one for large t. Finally m_alpha(t)≥e^(−t) for large t, and inert nonnegative slopes are covered by Dirichlet approximation or by the elementary bounded shortest-vector estimate for a unimodular rank-two lattice. This proves the exact formula. Thus ordinary Roth corresponds to sublinear cusp depth; a bound effective in the arithmetic marked height is the missing quantitative input.

## A fixed-field finite-data spoof with a measured archimedean cost

Fix a number field K of degree D≥2 with a specified real embedding, an integral residue class alpha_0 mod M O_K for any positive integer M, and a nonempty open real interval I. Within that single residue class there exist primitive algebraic integers generating K whose chosen real embedding lies in I and has any prescribed finite number of distinct approximants at error <q^(−2−ε). The approximants can be required to have successively large denominators. If I avoids 0 and 1, these targets also define nonsingular Legendre curves. At every marked odd good prime ideal at which the chosen class has alpha_0 and 1−alpha_0 units, the good reduction and hence its Frobenius polynomial stay fixed.

Proof: as before build a nested finite list of rational approximation neighborhoods inside I. Choose a primitive algebraic integer theta in K. The numbers
```
alpha = alpha_0 + M(a+b theta),   a,b in Z,
```
are dense in the chosen real line by irrational rotation, even with |b| arbitrarily large. Only finitely many b can place one of these elements in a proper subfield: there are finitely many subfields in a finite extension, and for each of them two distinct b would place theta in it after subtracting the rational a-term. Thus a generator lies in the last approximation neighborhood. Congruence fixes the coefficients of the Legendre curve modulo each marked prime ideal of M; smooth reductions then have identical Frobenius polynomials. At a marked bad cusp the truncated cusp depth is likewise fixed if the congruence is taken deeper than that depth.

The height used to buy the approximation list is not hidden. Keep alpha in a fixed compact real interval and send |b|→∞ in this construction. Then a=−b theta+O(1) in the chosen real embedding, and for every other embedding sigma,
```
|sigma(alpha)| = |b| · |M(sigma(theta)−theta)| + O(1).
```
All these coefficients are nonzero because theta is primitive and the distinct roots of its minimal polynomial are distinct. Since alpha is integral, the logarithmic absolute Weil height therefore obeys
```
h(alpha) = ((D−1)/D) log|b| + O_(K,theta,M,I)(1).
```
Thus even fixing the global field, finitely much integral data, several good elliptic Euler factors, and a bounded visible real coordinate does not bound the missing other-embedding cost. A rank-two cusp geometry alone cannot infer the global height or effective Roth from that information. The direction to test next is a higher-rank construction whose comparisons transport these conjugate archimedean costs without forgetting the original integral mark.
