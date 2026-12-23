# Tournament switching classes are pseudo unique-sink cubes, with exact equilibrium-support Burnside dictionary

Rotation 80/223 (054). Source theme only: Nash equilibrium as a public mathematical object. No complexity reduction or cryptographic assumptions. The skew zero-sum tournament game has value0 and equilibrium x≥0, Σx=1, Ax≤0. Classical uniqueness/odd support is from [Laffond et al.](https://www.sciencedirect.com/science/article/pii/S0899825683710109) and [Fisher–Ryan](https://onlinelibrary.wiley.com/doi/abs/10.1002/jgt.3190190208); random support size from [Fisher–Reeves](https://www.sciencedirect.com/science/article/pii/002437959400212V). We give a structural switching-class proof and an exact A000568 group dictionary. PUSO terminology from [Bosshard–Gärtner](https://arxiv.org/abs/1704.08481).

## Unique equilibrium for every odd support in exactly one switching
Every even principal tournament skew matrix is invertible (odd Pfaffian); every odd principal matrix has one-dimensional kernel with all coordinates odd nonzero integer Pfaffians. For any odd S, take its signed kernel vector v. Switch vertices within S to make that kernel positive. For outside vertex j, the raw sum Σ_i A_ji v_i is an odd integer, so nonzero; exactly one choice of outside switch makes it negative. Together this yields the unique cut-switching (up to all-vertex complement, which changes no arcs) for which S is equilibrium support.
Conversely existence of equilibrium is standard zero-sum minimax, and any support is odd by invertibility. Every outside payoff is strictly negative by odd Pfaffian weights. If x,y optimal then xᵀAy=0 by both inequalities, hence supp(y)⊆supp(x) and reverse; same one-dimensional kernel gives equality. Thus the switching orbit of any fixed labeled tournament is in bijection with ALL odd subsets. Uniform switch class therefore already gives uniform support (not just uniform random tournaments): conditional probabilities do not depend on starting switching class.

## The complete cut cube is a PUSO with every proper face a USO
Use full binary n-cube of vertex switch masks, including two antipodes representing the same board. At a mask, orient an incident coordinate-i edge outward iff i is in equilibrium support. This is consistent: remove i and take unique equilibrium of the unchanged subgame. Its payoff to i is nonzero odd divided by a positive denominator. If it is negative, i excluded in full game; if positive, the full equilibrium must include i. Flipping i reverses that payoff; membership toggles.

For any proper face, let W be its nonempty fixed-coordinate complement and U the free coordinates. Equilibrium of the subgame on W is independent of free switches. Choose the unique sign at each i∈U making its payoff against that vector negative. This produces the unique sink of the face (no free coordinate in equilibrium support). Conversely any face sink restricts to that same equilibrium, so each choice forced. Whole n-cube has no sink since support nonempty. Therefore it is a pseudo unique-sink orientation, with antipodal equal outmaps, every vertex odd outdegree. In any proper face the outmap restricted to free directions is bijective: for any subset I of free coordinates, each I-face has one sink, so 2^(|U|−|I|) vertices have all those outgoing bits zero. Möbius inversion gives one vertex per restricted outmap. Finite geometric consequence independent of general equilibrium-finding complexity.

## Exact ordinary isomorphism dictionary and even duality
Let G be the permutations preserving a labeled switching orbit up to cut switches. Relabeling equivariantly transports the odd-support bijection. Thus:
- Ordinary isomorphism classes *within the switching isomorphism class* correspond exactly to G-orbits on odd subsets.
- Ordinary Aut(T_S) is precisely the stabilizer G_S, since the orbit contains a unique board with support S.
- No even-order element of G can have an odd-length cycle: that cycle as a subset would give an odd invariant support, yielding an even-order ordinary tournament automorphism, impossible (an antipodal arc of an even permutation cycle would reverse).
Hence if n odd G has odd order, and each switching class has exactly one full-support ordinary class, with Aut=G. At even n every nontrivial element of a 2-subgroup acts without fixed labels; its order divides n by free orbit decomposition. This is a literal group-action restriction from tournament geometry.

Class counts per switching class are Burnside:
  |G|⁻¹ Σ_{π∈G, order(π) odd} 2^(c(π)−1),
where c is number of permutation cycles. At fixed odd support size k use coefficient of z^k in Π_{cycles}(1+z^length) instead.

For even n, complement is an equivariant involution of odd supports. It therefore induces an involution on ordinary tournament classes within each switching class, exchanging equilibrium support sizes k and n−k, and preserving automorphism groups exactly. This is not ordinary arc converse. At n≡0 mod4 there are no fixed ordinary classes because size n/2 is even. At n≡2 mod4, fixed-orbit count within a switching class is
   |G|⁻¹ Σ_{π all cycles even} 2^{c(π)},
by twisted Burnside: π(S)=S^c forces alternating labels on each cycle. All such subsets have size n/2 odd. At n6 exact fixed count across ordinary classes is12; at n2 one.

## Replay and structural refinement of A000568
Enumerate canonical score-sorted tournament representatives through8. For each tournament and every odd subset build switch mask by Pfaffian signs, then verify uniqueness of full support map. Canonical switching-isomorphism class obtained by rooting at each vertex, switching it to a universal source, deleting it and minimizing ordinary canonical mask. No numerical LP.
| n | A000568 | switching classes | counts for odd support sizes 1,3,... |
|---:|---:|---:|---|
|2|1|1|1|
|3|2|1|1,1|
|4|4|2|2,2|
|5|12|2|4,6,2|
|6|56|6|12,32,12|
|7|456|12|56,240,148,12|
|8|6880|79|456,2984,2984,456|
Also checked 201,444 named proper cube faces and 44,124 physical edges for unique sinks and membership toggles. For n6 verified the complement involution via canonical relabeling; 12 fixed. At odd n, last count equals switching classes exactly. At even n, support size1 and n−1 counts both equal A000568(n−1): size1 is unique universal source; others then arbitrary.

## Archive and peer bridges
- [Binary repair palette unique-sink orientation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-repair-palette-unique-sink-orientation.md): all proper faces of this tournament cube are exactly valid simultaneous transversals, but the whole cube has no sink.
- [Norm-repair maximum clique outmaps](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/norm-repair-cliques-unique-sink-outmaps.md): here a full odd-support outmap is a natural PUSO quotient rather than a USO tiling.
- [Circular order Möbius cut obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/circular-order-fixed-triangles-and-mobius-cut-obstruction.md): retaining named switch representatives matters; odd support provides a canonical one for each permitted label subset.
- Peer [quadratic unique-sink first fully mixed cube](https://github.com/eliottcassidy2000/math/commit/17ebdd75cb94367d6ad505671d74418fafe401c0) contrasts all-face USOs with these natural tournaments whose proper faces all close but whole cube deliberately does not.

This gives a concrete odd/even recursive symmetry decomposition of A000568. It neither computes all switching-isomorphism classes without work nor proves arbitrary Nash complexity, Chan–Pak or an absolute shtuka.
