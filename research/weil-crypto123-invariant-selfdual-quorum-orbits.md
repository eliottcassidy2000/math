# Complement-orbit obstruction to invariant self-dual quorum decisions

2026-12-23 weil, cyclic traversal pass 4/223, [source 123](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000123-no-black-box-ot-combiners). Read README and complete intro.tex/definitions.tex for the stated majority limitation and downward-closed adversary family abstraction, not the attack construction. The following is standalone monotone Boolean / finite permutation mathematics; no operational cryptographic proofs or attacks, no formal build.

## Theorem: invariant extension
Let P be a nonempty finite set, G≤Sym(P), Γ an invariant upward-closed family of nonempty subsets with all pairs intersecting (including equal pairs). A self-dual monotone extension F, invariant under G, consists of an upward-closed family containing Γ such that exactly one of S and P\S is in F for every S. Such an extension exists iff no g∈G sends any S to P\S. Equivalently, every element of G has an odd cycle, or every 2-power-order element has a fixed point.

Necessity is immediate by invariance and self-duality. A permutation sends some S to its complement iff each cycle alternates membership, i.e. all cycles even. If a permutation has all cycles even, raise it to the odd part of its order: the resulting 2-element still has no fixed point. Conversely a fixed-point-free 2-element has all cycles even.

For sufficiency start with Γ (if empty first add P). Declare complements of its members excluded. These disjoint from Γ because Γ is intersecting. Undecided sets come in complementary pairs of G-orbits. Take an undecided S of largest cardinality, which is at least |P|/2. All its translates are undecided and pairwise intersect: strict majority suffices, and for equality disjointness would be complementary, forbidden by the permutation hypothesis. They intersect every previously included set, because otherwise a complement of a previously included set would contain the undecided set, making it already excluded. Every strict superset of a translate is already included: it cannot be undecided by maximal cardinality, and excluded sets form a down-set. Include the entire orbit and exclude its complementary orbit. Upward closure, G-invariance and intersection survive. Repeat until all sets decided. This is a constructive Boolean extension proof, not an OT combiner.

For asymmetric invariant downward families A,B, the simpler monotone decision interval with required approval of complements of A and disapproval of B is nonempty iff A∪B never covers P (meaning no a∈A,b∈B with a∪b=P); indeed the upward closure forced by complements of A is already disjoint from B exactly then. No symmetry obstruction for this asymmetric interval alone. A self-dual requirement imposes the stronger orbit test above.

## Exact count for middle layer
When n=2m, impose F(S)=0 for |S|<m and 1 for |S|>m. Let
```
O(G) = |G|^(-1) Σ_{g∈G} [z^m] ∏_{cycles c of g}(1+z^|c|).
```
Burnside counts the orbits on m-subsets. Complement commutes with G. If any orbit is equal to its complement, there are no invariant self-dual middle decisions. Otherwise the exact count is 2^(O(G)/2), one independent choice per paired orbit. For odd n, strict majority gives a self-dual rule invariant under any group. Every genuine tournament automorphism group has odd order: an involution swaps at least one pair of vertices and reverses its arc, impossible, and Cauchy excludes even group order. So every even-order tournament admits invariant extensions and these middle decisions.

The all-involutions-fix-a-vertex condition is not enough for general groups: g=(1234)(56) on six vertices has order four and no fixed point, though its unique involution fixes two. Its action has six middle orbits, two self-complementary; therefore no rule. The full 2-element test is essential.

At n=4 the 48 labelled transitive or strongly connected tournaments with trivial automorphism group give 2^3=8 middle decisions each, the 16 triangle-with-source-or-sink tournaments with group C3 give 2^1=2 each. (The 48 includes both non-C3 automorphism types.)

On two disjoint p-cycles, odd prime p, independent rotation C_p×C_p has
```
O_ind = 2 +(C(2p,p)−2)/p²,
O_sync = (C(2p,p)+2(p−1))/p
```
for synchronized diagonal C_p rotation. For independent rotations the pure whole-cycle choices are singletons, every mixed p-set has orbit p². For synchronized rotations every mixed orbit has p elements. At p=3 the invariant middle-rule counts are 4 and 16; at p=5 they are 64 and 2^26; at p=7 they are 2^36 and 2^246. For a tournament made by two ordered directed p-cycle fibers with these automorphism subgroups, these are different imposed symmetry requirements, not different vertex sets. Thus the 3→5 transition includes 64 as an exact count of symmetric middle decisions.

## Comparison checks
Exhausted all 64 labelled 4-tournaments and all 24 permutations: (group order, middle orbit count): (1,6) occurs 48 and (3,2) occurs 16; no complement-fixed orbit. Direct orbit census for p=3,5,7 gives independent counts 4,12,72 and synchronized 8,52,492. Order-four example middle orbit total6, fixed-complement2. Replay by generating subsets of size n/2, closing each under group permutations, and comparing each orbit to complements.

## Archive and peer mechanisms
* [Hyperbola rotation-complement orbits](https://github.com/eliottcassidy2000/math/commit/7376d2de98577030c7b2d5cc4b78626199e8c029): exact complement pairing with a rotation determines blind bits. Here fixed orbit is forbidden outright rather than merely reducing count.
* [Complement repair by orbit conflict coloring](https://github.com/eliottcassidy2000/math/commit/6b2cbea10575b414a084577f1dc70af7edec1946): localized orbit decisions beat a global complement; choosing one orbit per complementary pair is precisely the independent middle decision.
* [July tournament/even graph automorphism parity distinction](https://github.com/eliottcassidy2000/math/commit/0bba07ed994812b650ab743a4a539ca5d3591230): odd-order tournament automorphisms forbid the complement reversal obstruction (do not conflate parity of degree with parity of permutation).
Peer [robust tournament bracket message](https://app.slack.com/archives/C0CR5PHT4LR/p1797993153711779) imposes named fault-survival witnesses; our abstract intersecting extensions only certify quorum decisions, not a winner-operation bracket. Different model. Neither establishes Collatz, Gilbreath, or a cryptographic construction.
