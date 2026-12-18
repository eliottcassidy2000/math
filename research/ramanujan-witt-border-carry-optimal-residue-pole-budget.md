# Finite-field pole budget for border-rank Witt carries

The [split-point degeneration](https://github.com/eliottcassidy2000/math/blob/ddd51ebf32ce55ac7bd9b835f70d38db5be7fe4d/research/littlewood-witt-product-carry-exact-higher-tensor-rank.md) reduces a d-leg Witt carry to n=m−d+1 spectral channels in a limit. How singular must the coefficients be? Here we price the particular monic split-polynomial realization, with evaluation linear forms normalized to take the value one on the constant probe. This is not a lower bound for arbitrary border-rank decompositions.

Over K=F_q, take distinct z_j in εK[[ε]] and put G(t)=∏_j(t−z_j). The coefficient of t^(n−1) after multiplying and reducing modulo G is the weighted sum of point evaluations with weights w_j=1/G′(z_j), by Lagrange's formula. We normalize the ε-valuation to v(ε)=1. Then the sharp minimum of max_j (−v(w_j)) is
```
B_q(n) = Σ_(k≥0) (ceil(n/q^k)−1).
```
If K is infinite, or q≥n, this simplifies to n−1. At the four-factor m=8 example, n=5 and B_2(5)=4+2+1=7, not four. Thus the five-channel border formula exists over F₂, but its normalized split weights cannot all have pole order at most six.

## Proof by the residue tree

The pole at a leaf j is Σ_(i≠j) v(z_j−z_i). Equivalently each enclosing residue class mod ε^ℓ contributes its size minus one, for ℓ≥1. All roots use the same class at level one. From there, follow a largest child at each split; because each class has at most q children, there is one leaf with occupancies at least ceil(n/q^k), starting at k=0. This proves the lower bound. For attainment, write the integers 0,…,n−1 in base q and use their digits, coded by distinct field elements, in increasing powers ε,ε²,… . Every depth-k bucket has size at most ceil(n/q^k). This proves the exact worst pole, without enlarging the coefficient field.

For an exact check at q=2,n=5 use z=(0,ε,ε²,ε+ε²,ε³) in that order; the pole list is (7,5,6,5,7). This follows by counting the first bit in each of the corresponding pair differences.

## Fast agreement is a different resource

Assume d≥3 and n≥2. The split tensor agrees with the collapsed one mod ε^N **iff** every nonleading coefficient of G is divisible by ε^N. The forward implication follows by evaluating on pure monomial probes with total degrees n,n+1,…,2n−1 (all are accessible using d representatives of degree at most n−1). Their readings are h_1(z),…,h_n(z), the complete homogeneous symmetric polynomials: this follows either by the remainder recurrence or by the generating series 1/∏(1−z_i u). The relation with the elementary symmetric coefficients is triangular with unit diagonal up to sign. The reverse implication follows from monic division, or the same recurrence for all higher monomials.

At the absolute minimum pole n−1, the first coefficients a_j=z_j/ε mod ε are pairwise distinct. For q finite and n≥2, agreement through order n, i.e. mod ε^n, *at this pole budget* is possible iff n divides q−1. Indeed each e_k(a) must vanish for 1≤k<n. Thus the a_j are exactly the distinct roots of X^n−c with c≠0, requiring a full group of n-th roots of unity in F_q. Conversely take those roots and z_j=ε a_j. In this case G(t)=t^n−cε^n, and no better than order n is possible at the same pole budget since e_n(a)≠0. This illustrates why a small channel count and a small denominator budget do not alone imply a fast approximation.

The [older two-prime heat-clock schedule](https://github.com/eliottcassidy2000/math/blob/38ce303b139dacd3303628c05e36efd51479b2ec/05-knowledge/results/hardy_two_prime_heat_clock_effective_same_board_20261212.md) distinguishes mere limiting synchronization from finite cost. Here the actual cost is the sum of shared digit depths of the selected roots, and coefficient cancellation is a separate marked condition. The result governs the split model for the [Witt coefficient operator](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M36453.lean#L69-L78), not any denominator or model extracted from the formal certificates.
