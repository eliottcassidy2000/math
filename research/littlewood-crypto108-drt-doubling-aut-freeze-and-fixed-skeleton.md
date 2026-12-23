# Ordinary automorphism group freezes in the dyadic DRT tower

Ordered session 149/223; pinned crypto-notes manifest directory 000108 (manifest only). Independent tournament/group structure extending 107's forced tight-cut census.

Let T_L be the DRT on 2^L-1 from repeatedly doubling the normalized skew Hadamard of order4. For L>=4, every tight 3→(2^(L-2)-1) cut has its source triangle exactly {o,i^+,i^-}, where o is the newly distinguished doubled index and i ranges over all old vertices (107). The intersection of these source triangles is precisely {o}. Hence o is intrinsically defined by the tournament and fixed by its entire automorphism group.

The outneighbors of o are the plus copies, its inneighbors the minus copies. Both subsets are therefore invariant. A minus copy i^- has exactly the same outneighbor set WITHIN the plus subset as its plus counterpart i^+ (exclude equal-index arc, which is a loss for minus). These old plus-internal outneighbor sets are distinct: if i beats j then j lies in one's set but not the other's. Hence the pairing from minus copies to plus copies is intrinsic. Every automorphism of T_L is determined by its restriction to the plus tournament T_(L-1), and acts by the same permutation on minus copies. Conversely every automorphism of the old tournament extends simultaneously on the two copies and fixes o, directly preserving all doubling arcs.

**Exact group law:** Aut(T_L)≅Aut(T_(L-1)) for all L>=4. At L=3 the seven-vertex DRT is Paley7, with Aut order21 and isomorphic to C_7 ⋊ C_3 (affine translations and square multipliers give 21, exhaustive check in 099). Thus the ordinary stabilizer is exactly the same group at every subsequent level, despite exponentially increasing tournament size and many new tight cut sizes.

## Orbit skeleton
At L=3 there is one vertex orbit of size7. Each doubling duplicates every old orbit in the plus/minus regions and adds one new singleton. Consequently for L>=3 there are 2^(L-3) orbits of size7 and 2^(L-3)-1 singleton orbits. At127 (L=7), exactly16 seven-point orbits and15 fixed vertices. The tournament induced on the fixed vertices is itself the smaller dyadic doubling tower: fixed vertices duplicate under restriction and add the fresh o, with identical orientation rule. At first appearance L4 it is a singleton.

## Ordinary group tower
The common group G=C7⋊C3 is centerless. Its order7 subgroup is characteristic, so after choosing generator t of translations and a with ata^-1=t², any ordinary automorphism sends t→t^u (u∈F7*) and a→t^v a^epsilon. The relation forces epsilon=1, and every u,v works. Thus Aut(G)=AGL1(7), order42, by conjugation with affine maps. The same argument for a generator of the entire order6 multiplier group shows Aut(AGL1(7)) is inner (order42); center trivial. Hence the first complete group rung of the frozen tournament stabilizer is exactly the next rung, not a growing countdown.

Three roots: prior finite ordinary automorphism-tower first-complete-rung research, the original A000568 marked tiling symmetry, and 127/Mersenne dyadic structure. This makes recursion of visible geometric cuts and ordinary stabilizer growth provably different quantities. No Collatz/halting equivalence follows.
