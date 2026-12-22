# Degree-nine four-spoke high wheel is universally reinsertable

The [octahedral six-star deletion](https://github.com/eliottcassidy2000/math/blob/cf940db265361c7c67cbdac60571ca90ecc6505f/research/hadamard-erdos151-degree-nine-octahedral-six-star-reinsertion.md) extends to the second nontrivial component of [Shannon's Platonic catalog](https://github.com/eliottcassidy2000/math/blob/418708d1b0ac13b147a6d4493fd3e37162d0123e/research/shannon-erdos151-degree-nine-four-page-platonic-surface-catalog.md). A minimum K4-free max-degree-nine triangle-NAE obstruction has no octahedral or four-spoke-wheel component in its all-four-page triangle complex. Only triangles and diamonds remain in that catalog.

## Forced exterior wheel collar

Let the wheel center be o and rim a,b,c,d in cyclic order. At o the four high neighbors form C4. By the exact collar lemma in the octahedron proof, it has four exterior double ports, two X=(x1,x2) touching a,c and two Y touching b,d; and one z neighboring all four ports but no rim vertex.

At rim a, its high neighbor o has degree four in the link, with independent port set {b,d,x1,x2}. The marked 93-type atlas has at most two degree-four sites among the four A ports, so the two known high b,d force x1,x2 to have degree <=3. The remaining B sites number at most four, and b,d each see exactly three among them (their links to o spend the fourth high page). They cannot see either x_i, by the actual link at o. If |B|=3, B is independent and the cut by the independent port set has zero defects. If |B|=4 and b,d miss distinct sites, the only possible B-edge joins the two missed sites, so the same cut has <=1 defect. Both are universally extensible. Therefore b,d miss the SAME site e_a, and the other three B-sites R_a are common to b,d. The B-graph has at least two edges, necessarily from e_a to R_a.

The rim edges ab and ad both have common-neighbor set {o} union R_a; hence the actual R_a sets agree around the entire rim, giving **one shared triple R** of external vertices. No member of R is adjacent to o.

**Guard:** adjacency of two degree-four sites in an original link does NOT by itself say the connecting original edge has four pages. Thus a high triangle-complex P3 need not equal the induced high-site graph. Use the complete marked link atlas rooted at the central spoke o: exactly two of its four A-port degrees are four (b,d); no type has more than two. The only three canonical types with two four-page A ports are B=3 with A=[1,1,14,14], [1,9,14,14], or [9,9,14,14]. This is a direct filter of the independently reproduced 93-type atlas. In the common labeling, e_a is the B0 middle of a P3, R=B1,B2,B3, and x1,x2 connect to e_a and optionally to r_a=B3. The exterior reduced link is a four-leaf star centered at e_a (two X and two R leaves) plus zero, one, or TWO edges between the fifth leaf r_a and the X vertices. The last possibility is the C4 high-site type, which we must retain even if the original all-high surface is just a wheel.

The opposite rim vertex has the same X-pair and the SAME R triple. Hence its optional edge set is literally identical, including r_a whenever nonempty, with the same frozen colors on all optional edges. Each phase s is forced to flip r_a exactly when some optional edge has frozen color s. Thus the four possible control types are no optional edge, only color 0, only color 1, or both colors. The two double-color controls at opposite rim vertices can never have different exceptional coordinates.

## Simultaneous repair for every outside coloring

Remove all five wheel vertices and legally color the rest by minimality. At o give all four exterior double spokes bit s_o, z-spoke opposite. At rim site i choose a bit s_i, color its two X/Y spokes and two R-minus-r_i spokes by s_i, e_i-spoke opposite. Let r_i's spoke be s_i unless we intentionally flip it. If any optional exterior edge r_i-x has frozen color s_i, a flip is mandatory (a nonmandatory flip is allowed too). All triangles with one wheel vertex are now bichromatic.

Denote the four hub-edge colors by h_i and rim-edge colors by g_i. A hub edge o-i forces h_i=1-s_o if s_i=s_o and is unrestricted otherwise, since its external common ports are the two X or Y spokes. A rim edge i-j shares exterior R: choose g_i opposite every color which their two three-bit R spoke words have in common at the same position. This is possible iff there are not both common colors. The only remaining constraints are the four internal triangular faces (h_i,g_i,h_{i+1}) being nonmonochromatic.

Here is a two-case universal construction for the no/one optional edge per site subcase:

1. Suppose there is a uniform s in {0,1} for the rim such that no adjacent pair has mandatory flips at the SAME r_i coordinate. Give every rim s_i=s, make only mandatory flips. Adjacent R words have at least one common s, and never a common 1-s, so take every g_i=1-s. Choose s_o=1-s, hence all hub colors free, and set h_i=s. Every triangle passes.

2. If neither uniform s works, the four rim sites must all have optional edges, with frozen colors 0,0,1,1 around the cycle after rotation (the two obstructing adjacent pairs are disjoint since their colors differ). The r-coordinates agree within each of those pairs, but we do not need that equality further. Write their order a,b,c,d with frozen colors (0,0,1,1). Put
```
(s_a,s_b,s_c,s_d)=(1,0,0,0), s_o=1.
```
Only b has a mandatory flip, so flip only its r-coordinate. Choose
```
(h_a,h_b,h_c,h_d)=(0,1,0,0)
(g_ab,g_bc,g_cd,g_da)=(0,1,1,1).
```
The hub edge oa is the only forced hub edge and receives 0. On ab the R words share only a 1 at b's flipped coordinate, so 0 is legal. On bc and cd the shared color is 0, so 1 is legal. On da the R words are opposite so 1 is legal. All four internal triangles are visibly bichromatic. This completes the universal extension.

## Complete third-chart repair (including both optional colors)

The following also covers the additional two-optional-edge chart, without assuming the high-site graph equals the all-high-face complex. Use the same star/phase palette, and use equal choices at opposite rim vertices. If a uniform phase s does not force both opposite-pair groups to flip at the same R-coordinate, choose it for all four rims with only mandatory flips. Rim edges then all take 1-s, center phase 1-s, hub edges s as above. If BOTH uniform phases fail, each group must have both frozen colors present and the same exceptional coordinate r. Choose alternating rim phases 0,1,0,1 and perform the mandatory flip at r everywhere. Their R-spoke words on adjacent sites are complements, so every rim edge is unrestricted. Choose center phase 0, hub colors 1,0,1,0 (the forced colors are 1 on the 0-phase sites); each face has differently colored hub spokes and every rim edge is free. This is a universal analytic repair of the full three-type collar.

Independent finite replay of all 12^4=20,736 raw registers (3 r-coordinates times 4 optional-color sets) finds 36 incompatible registers in our restricted palette. Every one requires BOTH frozen colors at ALL four sites, and NONE respects the actual equality of opposite-site optional-edge registers. For the original no/one-optional subbank, all 6,561 controls pass even without synchronization; restricted lift count 78–1126. The analytic construction above treats the true physical universe without any unjustified low-page assumption.

Three cross-topic archive sources: [Chan–Pak marked middle gluing](https://github.com/eliottcassidy2000/math/blob/54a7d94f4891662894d66c83a17ed86184a63d35/research/chan-pak-asymmetric-middle-gluing-and-marked-three-count-recursion.md) for the single optional interface bit; [four-vertex pentagon signed-six stencil](https://github.com/eliottcassidy2000/math/blob/e0220cda5858512181ba794c2e5ad369958f50e3/05-knowledge/results/four_vertex_pentagon_quartet_atlas_20261206/SIGNED-SIX.md) for complementary short orbit repairs; [October metagraph port rigidity](https://github.com/eliottcassidy2000/math/blob/e0220cda5858512181ba794c2e5ad369958f50e3/05-knowledge/results/metagraph_port_rigidity_20261023/PROOF.md) for the fact that a marked cyclic cut needs exactly one additional correction.

This is a physical five-star reinsertion theorem. It removes the wheel entirely, even when its individual four-page hub edges do not meet a universal two-star test. The remaining all-high faces form triangles and diamonds; isolated four-page edges also remain. No unrestricted #151 claim.
