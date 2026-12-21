# The Petersen slab loses symmetry when its triples become tournament tilings

**Exact statement.** On the ten opposition pairs of the five-cube slab, let (T) be the symmetric three-point register of [Euler's hidden-sixth-coordinate construction](https://github.com/eliottcassidy2000/math/blob/f75c9fb52948c62a10d6df13802e4c2b9be6e36c/research/euler-five-cube-slab-petersen-two-graph-and-tower.md). Refine it by any labeled tournament switching class (oriented triple register (R)). The largest joint fixed-sign group is **9**, attained by (C_3^2). The largest joint group allowing *simultaneous* reversal of (T) and (R) is **10**, attained in two ways, by (D_{10}) and (C_{10}). Thus the unrefined 720→1440 step cannot be represented as a symmetry step of a single retained tournament tiling. This concerns the marked action on ten points, not the abstract ordinary automorphism tower of a tournament.

## Partitions and gauge

Represent the ten points by the masks of the triples containing coordinate 0 on six coordinates. Set (s(x,y)=+1) if the representatives intersect in two elements, else (-1); (T=s_{xy}s_{yz}s_{zx}). For a skew tournament sign (a_{xy}), set (R(x,y,z)=a_{xy}a_{yz}a_{zx}); it alternates under transposing arguments. Switching the incident edges of a vertex cancels from every triple. Conversely equality of all the triples implies switching, by fixing signs from one base vertex. The ratio (TR) is also an oriented register, from the skew sign (sa). Therefore the same bound applies if the refinement is presented as a skew orientation of (T) by multiplication. By the [canonical path gauge](https://github.com/eliottcassidy2000/math/blob/f99bb422d91d35793c5449dfc04d1e7883ede41f/01-canon/theorems/THM-474-tilings-are-switching-classes.md), the refinement really is one labeled tiling rather than one particular choice of its edge signs.

For fixed signs, the joint group is a subgroup of the coordinate (S_6). Every nonidentity coordinate involution fixes some opposition point: a single or double transposition stabilizes a three-subset, and a triple transposition takes a transversal to its complement. It also swaps a pair of points, since the action is faithful. The fixed point together with a swapped pair gives a triple on which alternation rules out the involution. Hence this group has odd order dividing 45. Order 15 or 45 forces a normal Sylow five-subgroup (the Sylow number divides 3 or 9 and is 1 mod 5), but its normalizer in (S_6) has order 20. Thus the bound is 9. Two separate three-cycles give (C_3^2), which acts without edge reversals on its unordered-pair orbits; orient those orbits consistently to attain it.

## Why a signed reflection cannot double the nine

If the joint sign character is nontrivial, its kernel has one of the orders 1, 3, 5, 9. The only order above ten would be 18, with kernel a Sylow (C_3^2) of the coordinate group. Identify that kernel with (mathbf F_3^2), with the single three-cycles on the axes and double three-cycles on the diagonals. A reversing permutation acts by the exceptional outer class on (S_6). It exchanges single and double three-cycles: an order-six element of type (3)(2) cubes to a transposition, so its image cubes to a triple transposition and must be a six-cycle; taking squares proves the claim.

Any reversing element (g) of the proposed order-18 group has (g^2) in the abelian kernel, so its linear conjugation action on the kernel squares to the identity. But its matrix sends axes to diagonals, hence all four entries are nonzero. Write it (egin{pmatrix}a&b\\c&dend{pmatrix}). Squaring to the identity requires (d=-a) and (a^2+bc=1). Since (a^2=1), this forces (bc=0), a contradiction.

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

No degree-57 existence claim follows.
