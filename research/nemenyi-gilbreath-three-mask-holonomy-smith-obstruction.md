# Pairwise forest overlaps can hide a three-mask holonomy dependence

For the [shared-label palette model](https://github.com/eliottcassidy2000/math/blob/3cfb20d8cddd73dac91fe845f0c8a8aa1cae415c/research/heraclitus-gilbreath-holonomy-two-mask-correlation.md), joint independence does not follow from pairwise forest intersections. On the six edges of a tetrahedron, the three Hamilton-cycle masks already give a counterexample. Each pair overlaps in two disjoint edges. For the regular palette of a finite group Γ of order N, all three masks are compatible with probability
```
#{g∈Γ : g²=1}/N³.
```
The three counts are pairwise independent and are jointly independent exactly when N is odd. For Γ=C₂ their success bits are fair and product of the three binary signs is always +1, so any two determine the third.

## The marked tetrahedron

Gauge away the edges incident with vertex 0. Given these star labels, the three remaining labels a,b,c on the forward edges 12,13,23 are independent uniform, because each is translated on the left and right by fixed group elements. Take cycles 01230, 01320, 02130. In the regular palette a cycle has compatible colorings precisely when its ordered holonomy is the identity, and then it has N choices. Their holonomies are ac, bc⁻¹, a⁻¹b after the gauge. Setting all to the identity gives a=b=c and a²=1; Cauchy's theorem gives a nonidentity such element for even N and none for odd N. Each pair of equations has probability N⁻², both directly and by its forest overlap.

When N is odd all eight joint success-bit probabilities are the independent ones, by inclusion–exclusion from the marginals, pair intersections, and triple intersection. When N is even the triple mass is larger. This is a three-read obstruction in the same four-vertex geometry as the tournament root-star mark; it is not a statement about unlabeled tournament equivalence.

## Exact test for any number of masks over a finite abelian regular palette

For each mask choose an integer cycle basis by adjoining its off-tree edges to a spanning forest. Express the basis cycles in any fixed integral cycle basis of the union; concatenate these row lists into an integer matrix M with m rows. Gauging a spanning forest of the union leaves a uniform vector of independent Γ labels on its off-tree edges, so the concatenated holonomy read is the linear map M on that finite abelian group. Let d₁,…,dᵣ be its nonzero Smith entries, with r its rational rank. The joint success probability is
```
N^(−r) · ∏_(j=1)^r |Γ[dⱼ]|,
Γ[d] = {g : d g=0}.
```
Indeed unimodular operations are automorphisms on the corresponding powers of Γ, after which the image is a product of the multiplication-by-dⱼ images. The same formula applied to every subcollection, followed by inclusion–exclusion, gives the whole joint count law. For any nontrivial Γ the counts are mutually independent exactly when r=m and each dⱼ is coprime to N: that condition is exactly surjectivity of the joint read, while failure increases the joint all-success mass over N⁻ᵐ.

The tetrahedron's three rows, in the star chord coordinates, are (1,0,1), (0,1,−1), (−1,1,0), with Smith entries (1,1,2). Thus even rational independence of every cycle row can miss the coupling, which is revealed by the [marked integral lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md), rather than by an overlap count or a rational rank. The count replay over cyclic palettes of sizes 2,3,4,5,6,8,9,10 enumerates the N³ triples and checks the joint mass is gcd(2,N)/N³. The result is confined to the random-label model and says nothing about prime adjacency.
