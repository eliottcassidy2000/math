# All finite-field spatial Pascal clumps: exact order statistics and q-dependent variance

The [three-projection rank proof of the unaligned binary Poisson limit](https://github.com/eliottcassidy2000/math/commit/fd1f6854582d7270d5c2e4fe46251e5c1092a0b3) extends without changing its exponent counting to EVERY fixed finite field F_q and to the full spatial point process. This also makes precise the hierarchy of base-2,3,4,5 null models, not just the zero flag count.

Take N iid uniform F_q symbols; iterate forward differences Δx_i=x_(i+1)−x_i. Let Z_L be the number of all-zero L-windows over all rows. Assume L→∞, N² q^(−L)/2→λ∈(0,∞). Define the triangular spatial domain D={(u,v):u,v>=0,u+v<=1}, with normalized area measure ν=2 du dv.

## 1. Complete marked point process limit

A seed is an interior maximal run of a NONZERO constant field value a, length L+1+j, with its two adjacent guards different from a. Record its scaled start/row (i/N,r/N), excess j>=0, and the fully specified triple (left guard, a, right guard). There are (q−1)^3 possible triples. Conditional on any exact triple and j, its span is X^i(X−1)^r P_<L+j+3. Its event probability is q^(−L−j−3). For a Jordan-measurable subregion E⊂D the number of admissible starts is N² area(E)+o(N²); the strip lost at the row boundary has width O(L/N). Thus each exact triple and mark has limiting intensity λ q^(−j−3) ν(E).

Every finite collection of disjoint spatial bins with boundary of Lebesgue measure zero, fixed marks and exact triples has independent limiting Poisson counts, by the three-projection factorial-moment proof. The only checks for changing fields are these:
* X and X−1 are distinct coprime factors over every field (including characteristic two), with the same possible valuation intervals and degree intervals. The count of location tuples and rank bounds do not depend on characteristic. Replace 2^(-rank) throughout by q^(-rank), still q^(-L)=O(N^-2).
* Two distinct compatible exact seed events at different rows have intersection span of rank<=4. Indeed on the contained interval the t-th difference of the earlier nonzero constant run is zero except for at most two endpoint contributions from its differing guards. Agreement with a higher nonzero constant run, itself with at most two guard positions, forces the overlap length<=4. At the same row two distinct maximal runs can be adjacent with different nonzero values, but share at most two guard/interior boundary positions. Distinct exact patterns at the same run/start are incompatible. This preserves the rank gain in the exceptional local cluster.
* The proof of joint factorial moments ignores spatial restrictions in all upper bounds on bad tuples, and multiplies the independent product of first moments for the remaining tuples. Hence no change to the exclusion count is needed.

Summing exact triples and marks gives a Poisson process of roots on D with intensity measure β ν, where
 β = λ (q−1)^2/q².
Given a root, its mark j has distribution (1−1/q)q^(−j), independently its spatial location is uniform on D and its guard/color triple is uniform over the (q−1)^3 options. To pass to the whole marked process, tail expected root counts for j>J are uniformly O(q^(-J)); compactness of D and finite-bin convergence give the claimed finite-intensity point process convergence. No row or start alignment is imposed.

## 2. Compound Poisson random measure of zero windows

Each maximal constant k-run maps to the unique maximal zero (k−1)-run in the next row, at the same start; conversely every zero run has that constant parent. Iterating back gives a nonzero constant seed or an input zero run. Distinct children do not merge because adjacent differing constants produce nonzero edge differences. Thus the exact triangular clump weight for a seed mark j is W_j=(j+1)(j+2)/2, as over F2. Boundary roots and input zero runs contribute vanishing expected total O(N q^-L) with fixed q. Polynomially weighted mark tails are uniformly summable.

The spatial counting measure of zero L-windows therefore converges to sum_{roots k} W_(J_k) δ_(U_k,V_k). Indeed for fixed marks j all descendant starts/depths differ from the root by O(j+1) lattice steps, so scaled displacement vanishes. Truncate marks using the weighted tail bound and apply finite marked process convergence. In particular counts in disjoint spatial regions converge independently to compound Poisson laws with the local intensity βν(E), despite all the exact short-scale Pascal correlations. The full PGF is
 exp[β (sum_{j>=0}(1−1/q)q^(−j) z^((j+1)(j+2)/2)−1)].

The first moment of W is 1/(1−1/q)², so E Z→λ. The second moment is (1+4/q+1/q²)/(1−1/q)^4 (sum the square of the triangular number by differentiating the geometric series). Therefore the limiting compound law has variance
 λ (q²+4q+1)/(q−1)².
The original Z_L variances also converge to this value by the same compatible-pair bound and weighted clump moment calculation: offdiagonal joint covariance O(N²(L+j+k)^2 q^(−2L−j−k)) is negligible, with polynomial geometric summability, while diagonal terms give β E W². For q=2,3,4,5 the exact coefficients are respectively 13,11/2,11/3,23/8. This is a literal finite-field change of geometry for the variance, not a claim about Bott periodicity or Platonic solids.

## 3. Spatial extreme laws

For every fixed region E with null boundary, the probability of no L-window in E tends to exp(−βν(E)). Thus the longest zero-run threshold is exact globally and locally. Conditional on at least one seed, the largest excess mark among Poisson roots has CDF
 P(max J≤j | at least one) = [exp(−β q^(−j−1))−exp(−β)]/[1−exp(−β)], j>=0.
Locations of the largest clumps (with ties resolved uniformly using independent continuous random tie tags) are uniform in D, independent of the largest mark. This follows from independent spatial marks; the limiting finite Poisson process has no spatial collisions. The exact number of equally largest clumps and all higher ordered maxima follow by the independent counts β(1−1/q)q^(−j). The original finite-row deviation must be viewed on the integer lattice through subsequences with fixed λ.

## Crosswalk

- [Pascal admissible clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ambient-clock-versus-admissible-pascal-clock.md): the field change preserves the physical parent map and named cut boundaries; the probability clock varies q.
- [Golay affine-centroid positioning](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/golay-affine-centroids): keeping positions as random marks retains the genuine spatial clump geometry; aggregating to a scalar only preserves the triangular mass law.
- [Signed sieve interactions](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/signed-sieve-covers.md): the common equality class across three coordinate projections is the missing joint overlap check, independent of q.
The finite-field null array still has iid uniform raw symbols. No assertion of independence for actual consecutive primes, no solution of Gilbreath, and no transfer to a different nonlinear automaton without redoing its seed geometry.
