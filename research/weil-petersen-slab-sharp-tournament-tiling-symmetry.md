# The Petersen slab loses symmetry when its triples become tournament tilings

**Exact statement.** On the ten opposition pairs of the five-cube slab, let (T) be the symmetric three-point register of [Euler's hidden-sixth-coordinate construction](https://github.com/eliottcassidy2000/math/blob/f75c9fb52948c62a10d6df13802e4c2b9be6e36c/research/euler-five-cube-slab-petersen-two-graph-and-tower.md). Refine it by any labeled tournament switching class (oriented triple register (R)). The largest joint fixed-sign group is **9**, attained by (C_3^2). The largest joint group allowing *simultaneous* reversal of (T) and (R) is **10**, attained in two ways, by (D_{10}) and (C_{10}). Thus the unrefined 720→1440 step cannot be represented as a symmetry step of a single retained tournament tiling. This concerns the marked action on ten points, not the abstract ordinary automorphism tower of a tournament.

## Partitions and gauge

Represent the ten points by the masks of the triples containing coordinate 0 on six coordinates. Set (s(x,y)=+1) if the representatives intersect in two elements, else (-1); (T=s_{xy}s_{yz}s_{zx}). For a skew tournament sign (a_{xy}), set (R(x,y,z)=a_{xy}a_{yz}a_{zx}); it alternates under transposing arguments. Switching the incident edges of a vertex cancels from every triple. Conversely equality of all the triples implies switching, by fixing signs from one base vertex. The ratio (TR) is also an oriented register, from the skew sign (sa). Therefore the same bound applies if the refinement is presented as a skew orientation of (T) by multiplication. By the [canonical path gauge](https://github.com/eliottcassidy2000/math/blob/f99bb422d91d35793c5449dfc04d1e7883ede41f/01-canon/theorems/THM-474-tilings-are-switching-classes.md), the refinement really is one labeled tiling rather than one particular choice of its edge signs.

For fixed signs, the joint group is a subgroup of the coordinate (S_6). Every nonidentity coordinate involution fixes some opposition point: a single or double transposition stabilizes a three-subset, and a triple transposition takes a transversal to its complement. It also swaps a pair of points, since the action is faithful. The fixed point together with a swapped pair gives a triple on which alternation rules out the involution. Hence this group has odd order dividing 45. Order 15 or 45 forces a normal Sylow five-subgroup (the Sylow number divides 3 or 9 and is 1 mod 5), but its normalizer in (S_6) has order 20. Thus the bound is 9. Two separate three-cycles give (C_3^2), which acts without edge reversals on its unordered-pair orbits; orient those orbits consistently to attain it.

## Why a signed reflection cannot double the nine

If the joint sign character is nontrivial, its kernel has one of the orders 1, 3, 5, 9. The only order above ten would be 18, with kernel a Sylow (C_3^2) of the coordinate group. Identify that kernel with F₃², with the single three-cycles on the axes and double three-cycles on the diagonals. A reversing permutation acts by the exceptional outer class on (S_6). It exchanges single and double three-cycles: an order-six element of type (3)(2) cubes to a transposition, so its image cubes to a triple transposition and must be a six-cycle; taking squares proves the claim.

Any reversing element (g) of the proposed order-18 group has (g^2) in the abelian kernel, so its linear conjugation action on the kernel squares to the identity. But its matrix sends axes to diagonals, hence all four entries are nonzero. Write it `[[a,b],[c,d]]`. Squaring to the identity requires (d=-a) and (a^2+bc=1). Since (a^2=1), this forces (bc=0), a contradiction.

## Exact ten-point witnesses

Let (A) be the action of the coordinate cycle ((0,1,2,3,4)). The following images are in increasing-mask order. The first row gives an outer involution inverting (A); the second gives one commuting with (A). Both reverse (T) and fix no point.

```python
from itertools import combinations
m = [x for x in range(64) if x&1 and x.bit_count()==3]
def perm(p):
    b = [sum((x>>i&1)<<p[i] for i in range(6)) for x in m]
    return tuple(m.index(x if x&1 else x^63) for x in b)
A = perm((1,2,3,4,0,5))
I = tuple(range(10))
def comp(a,b): return tuple(a[i] for i in b)
def T(t):
    return (-1)**sum((m[i]&m[j]).bit_count()==1 for i,j in combinations(t,2))
for g, inverted in [
    ((2,6,0,7,5,4,1,3,9,8), True),
    ((7,6,3,2,9,8,1,0,5,4), False)
]:
    assert comp(g,g)==I and all(g[i]!=i for i in I)
    assert comp(comp(g,A),g)==(tuple(A.index(i) for i in I) if inverted else A)
    assert all(T(t)==-T(tuple(g[i] for i in t)) for t in combinations(I,3))
```

For either witness, orient each unordered-pair orbit with the sign character: (a_{hx,hy}=epsilon(h)a_{xy}). This is well defined. A nontrivial positive element has order five and fixes no unordered pair. Each negative element fixes no vertex (in the dihedral case all are conjugate to (g); in the cyclic case the other negative elements have a power equal to (g)). Thus whenever a negative element stabilizes an unordered pair, it swaps its endpoints, exactly the required skew rule. Multiplying three edge signs now gives the desired covariance on (R).

## Archive links and a next test

* The [old graph-vs-tournament gauge mismatch](https://github.com/eliottcassidy2000/math/blob/f99bb422d91d35793c5449dfc04d1e7883ede41f/01-canon/theorems/THM-1430-graph-switching-is-exactly-E-n.md) distinguishes the two quotient types; this gives a sharp loss even on one fixed underlying graph-switching class.
* The [three-cube marked tower](https://github.com/eliottcassidy2000/math/blob/197d0f1889728eec6b52b05bd24563029e19257c/research/weil-octahedral-cube-slab-polar-lattices-tournament-dual-towers.md) had a central abstract shear that did not lift geometrically. Here even the complete signed outer group fails to lift to one tiling; the obstruction is already a fixed point and a swapped pair, before any spectral calculation.
* The [prime cap twelve rook model](https://github.com/eliottcassidy2000/math/blob/f99bb422d91d35793c5449dfc04d1e7883ede41f/research/gilbreath_cap_twelve_165_site_rook_20261214.md) has a different meaning for its rook moves. This suggests a concrete test there: does the named missing-residue data admit an alternating triple mark, or do exact involutions again require a fixed-sign subgroup of odd order? The prime-window statements are not transferred by the graph analogy.

## Two further tests from the discussion

**Coordinate readout, without enumeration.** [Littlewood's one-lie bank](https://github.com/eliottcassidy2000/math/blob/d31a7ffde009ab8d22c1f99e822f5c9228f28ef8/research/littlewood-petersen-slab-hidden-coordinate-one-lie.md) reduces fixed reads to a multigraph on six hidden names. Write d_i for degree and D_ij for incidence-word distance. Each of the m queries separates 2×4 pairs, and the incident distance sum at i is 2m+2d_i. These facts give a short completion of the parity approach to eight reads: a signed one-lie bank requires D_ij = 3, 4 or 5, and parity is d_i+d_j. Same-parity pairs have distance 4; cross pairs have odd distance. There must be mixed parities since 8m=64 is not 15×4. The classes have sizes two and four, since the number of odd degrees is even. Exactly six of the eight cross distances are 5. In the four-name shore, if a vertex has h such distances then its incident distance sum is 18+2h, so d_i=1+h. If that shore is even, each h is 1, giving only four distances 5. If it is odd, each h is 0 or 2, so three names contribute two each, making both degrees on the two-name shore equal to 3 by the incident-sum identity. That contradicts even parity on that shore. Thus eight reads are impossible, without a finite bank search.

For **one known erasure** instead of one wrong bit, the exact fixed budgets are five for the name alone and six for the name plus sign. For the first, four queries would require D ≥ 2, forcing d_i ≥ 1 from 8+2d_i ≥ 10. A selected edge incident to a degree-one vertex must have its other degree at least 3; degree sum 8 then forces one degree-three vertex and five leaves, which cannot all be supported. A five-edge star attains the bound. For the signed problem, five queries require 2 ≤ D ≤ 3, so 10+2d_i ≤ 15 forces d_i ≤ 2. Any degree-two vertex then needs four odd-distance partners, hence four degree-one vertices, making total degree at most eight rather than ten. A six-cycle attains the bound since distances are 2 and 4. The impossibility at the stated budgets implies smaller ones fail by padding.

**Larger folded slabs.** For the invariant signed-intersection register on complementary pairs of k-subsets of 2k coordinates, k ≥ 3, any coordinate involution fixes a pair: take a stable k-set when the involution has fixed coordinates (use full transposition pairs and then singles), or take a transversal of its transposition pairs if it has none. Every nonidentity involution moves a pair: with fixed coordinates, include one fixed name and separate one exchanged pair; with no fixed coordinates, include a full transposition pair and separate another. Therefore the fixed-sign subgroup of any oriented refinement is odd, in every dimension. Conversely every odd subgroup admits an invariant orientation and hence a refinement. Under [Lagrange's higher-rung reconstruction](https://github.com/eliottcassidy2000/math/blob/de31df06ae58227a48ac70156fa6807b9976adef/research/lagrange-hypersimplex-triangle-bias-reconstructs-folded-distance.md) when the unsigned group is the coordinate group and no reversal survives, the exact maximum reduces to the largest odd subgroup order of the coordinate group.

No degree-57 existence claim follows.
