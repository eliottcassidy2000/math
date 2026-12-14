# Exact comparison-layer ranks for the next bit of a signed wall read

The [mod-four sign ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/ba001c5b512d5a4cfac1dee884641d40194fb30b/cards/marked-ray-escape/gilbreath-dyadic-wall-mod-four-marked-signs.md) shows how a named physical comparison toggle changes one more bit of each frozen wall-transport coefficient. At a dyadic read the layer next to the sources gives disjoint pair differences. We determine the simultaneous span for *any* set of layers, at any depth N, and find the smallest full dyadic bank.

Number backward layers from the wall by a=0,…,N−1, so a gate at address j feeds its two backward neighbors j,j+1 in the next layer. Compare one frozen signed-comparison board with a fixed reference signed-comparison board. The coefficient differences are even. Map their halves modulo 2 to a binary polynomial in x, with coefficient i at source address i. The reference may have arbitrary gate signs; modulo 2 every path segment is ordinary Pascal.

## Projective chart: unions of principal downsets, exactly

A toggle at gate (a,j) produces zero unless j is a submask of a, since its prefix path count is binom(a,j) modulo 2. When j⊆a the change polynomial is
```
x^j (1+x)^(N−a)
```
because both edges are changed and the remaining N−a−1 comparisons supply the rest of the Pascal factor. Multiple toggles add: products with at least two sign changes have factor 4 before division. Use the invertible change of coordinates
```
B_N(P)(y) = (1+y)^N P(y/(1+y)).
```
The transformed one-gate vector is y^j(1+y)^(a−j). Since j⊆a, subtraction is borrow-free and a−j has the complementary bits of a. Its support consists exactly of monomials y^i with j⊆i⊆a. For fixed a it is the zeta matrix of the subsets of a, triangular with ones on the diagonal, so this entire layer spans exactly the monomials indexed by submasks of a.

Therefore for any set of entire layers A the rank is
```
# { i : i ⊆ a for some a in A }.
```
The formula also supplies a physical synthesis by binary back substitution in each chosen layer. The unrestricted rank is N and the original-coordinate image is the space of even-weight correction vectors: every vector above is divisible by 1+x, and that hyperplane has dimension N. This invariant is about differences between boards obeying the physical two-edge gate rule, not about arbitrary independent edge flips.

## Dyadic depth N=2^s−1

A collection of layers spans the full N-dimensional image **iff it contains each** of
```
a = 2^s−1−2^b,   b=0,…,s−1.
```
They are the maximal proper masks: each is its own only possible containing layer, and every proper mask is in at least one of their downsets. So exactly s layers suffice, and no other s-layer selection is full.

The last k consecutive layers for 1≤k≤N have rank
```
2^s − 2^(s−1−floor(log_2 k)).
```
Their missing-bit masks run from 1 to k. They contain exactly the maximal layers omitting a bit 0 through floor(log_2 k); all other selected layers are subordinate to one of those. The unseen monomials are those with *all* those bits present. In particular the last one has rank 2^(s−1), the last two rank 3·2^(s−2) when s≥2, and the whole final contiguous block must reach k=2^(s−1) to recover all bits. The first k layers from the wall, conversely, have rank k since 0,…,k−1 is already closed under submasks.

Independently checked all layer subsets at depths 1 through 12 (8,190 choices), comparing rank by binary elimination of actual polynomials with the downset counts. In applications the defect source parity can hide some of these coefficient changes from a single weighted wall sum. No claim is made that choosing frozen comparison signs arbitrarily can be realized by actual primes, or that the mod-eight remainder is determined. Use the rank formula to distinguish missing transport information from cancellation among terms whose coefficients are known.

## Archive routes

- [Potts tie-induction](https://github.com/eliottcassidy2000/math/blob/2476ce4fbe27a5d5ff644c860ba11a48734f881d/07-reflections/everything-as-coloring-tie-induction-and-the-potts-unification-s699.md): one physical sign is attached to a pair of incidences, not two independent edges. This is why the reachable correction vector has even total weight.
- [Jelonek strict-transform shear](https://github.com/eliottcassidy2000/math/blob/6e2a2bfc47d70881158543b95fdca24bd87a1345/07-reflections/jc2-jelonek-cusp-strict-transform-target-shear-compiler-kps-S188.md): an invertible chart change can expose the actual strata without losing the marked lift. Here it reveals the full subset zeta basis.
- [Multiplicative Singer phase-marker boundary](https://github.com/eliottcassidy2000/math/blob/92dd22a5da5171aadbadab08b936400f92ec4272/07-reflections/lrc-multiplicative-singer-twelve-balance-phase-marker-boundary-2026-08-03.md): identical ranks or cardinalities need not mean identical physical incidence. The maximal-layer obstruction gives an explicit missing mark rather than a dimension analogy.
