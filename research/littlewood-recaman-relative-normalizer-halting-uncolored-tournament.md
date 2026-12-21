# The Recamán normalizer halting variant needs no edge colors

[Weil's construction](https://github.com/eliottcassidy2000/math/blob/4011d2d8a02ae991a63219f3216b6a91f2684323/research/weil-recaman-tournament-normalizer-halting-variant.md) asked whether the edge colors can be removed. They can. There is a **fixed computable uncolored tournament** with one machine-dependent marked orbit partition whose release-and-repartition iteration stabilizes at a finite stage iff the machine halts, and first stabilizes at ω otherwise. Keeping the full automorphism group or just finite-support automorphisms gives the same finite-stage partition readout. They differ in what a subgroup limit remembers. The marked reset and the infinite tournament remain essential to this proof; it is not an explicit finite seed for G↦Aut(G).

## Build the fixed uncolored tournament

Keep the finite clocks K_j from Weil: Z/3^j ⋊ C_(3^(j−1)), with action by 4. Their orders are 3^(2j−1), so none is the exceptional C₃×C₃. By the [Babai–Imrich tournament regular representation theorem](https://people.cs.uchicago.edu/~laci/pub/pub31_bib.html) (also cited in the [semiregular representation paper](https://www.sciencedirect.com/science/article/abs/pii/S0097316524000918)), each K_j has a finite tournament whose full automorphism group acts by the left regular representation. This is effective without a complexity assumption: enumerate inversion-pair orientations of the Cayley tournament and test every permutation until the full group is exactly the left translations.

Each resulting finite tournament is strongly connected: its automorphism group is vertex transitive, whereas a tournament with more than one strong component has those components intrinsically totally ordered. Take the ordered join over j=1,2,… . Its strong components are precisely the finite blocks. An automorphism induces an automorphism of their natural order, hence fixes every block. Therefore the full group is the direct product ∏ K_j, and its subgroup of permutations moving only finitely many vertices is the restricted direct sum ⊕ K_j. No arc or block colors are used. The vertex set can be named computably by pairs (j,x) with x∈K_j, and any arc query requires at most the terminating search for one finite block.

## The reset and its limit

Use Weil's bounded Recamán-record tests at setup. In each block, mark the orbit partition H_j x and distinguish its identity block H_j. Dropping that one mark changes the stabilizer from H_j to its normalizer; read the new orbits inside the block, and distinguish the resulting orbit of 1. The clocks give
```
H_j(n) = P(j,min(n,j)) if the factor is active, otherwise K_j.
```
The full stabilizer is the product of these factors; the finite-support one is their restricted sum. Both produce exactly the same orbit partition on the tournament vertices at every finite step. A first halt leaves only finitely many active factors, so this partition stabilizes finitely. Nonhalting leaves every clock active. The j=n+1 block certifies a strict change at every finite stage n. At ω the union of the orbit relations fills every block and is stable.

There is an exact distinction at that limit. In the restricted-sum version the union of the finite-stage subgroups is all of ⊕ K_j. In the full-product version a nonhalting run has subgroup union
```
H_ω = { (a_j,b_j^m_j)_j : sup_j (j−v₃(a_j)) < ∞ },
```
where use v₃(0)=j in coordinate j. It is proper in ∏ K_j but is already self-normalizing. Indeed the element (b_j)_j belongs to H₀. Conjugating it by (a_j,b_j^m_j)_j produces translation coordinates −3a_j. If the conjugate is in H_ω, the original translation depths are uniformly bounded too (they differ by at most one), so the conjugator is in H_ω. Conversely elements of the subgroup normalize it. The full product and this proper self-normalizing subgroup have **identical orbits on vertices** at ω. Thus the partition readout works for detecting finite stopping but loses uniform support information at the limit.

We can now remove edge colors without running the simulated machine inside the successor operation. Removing the named partition reset or replacing the infinite board by a single explicit finite seed remains a different, open target.
