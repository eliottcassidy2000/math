# Degree-nine four-spoke high wheel is universally reinsertable

The [octahedral six-star deletion](https://github.com/eliottcassidy2000/math/blob/cf940db265361c7c67cbdac60571ca90ecc6505f/research/hadamard-erdos151-degree-nine-octahedral-six-star-reinsertion.md) extends to the second nontrivial component of [Shannon's Platonic catalog](https://github.com/eliottcassidy2000/math/blob/418708d1b0ac13b147a6d4493fd3e37162d0123e/research/shannon-erdos151-degree-nine-four-page-platonic-surface-catalog.md). A minimum K4-free max-degree-nine triangle-NAE obstruction has no octahedral or four-spoke-wheel component in its all-four-page triangle complex. Only triangles and diamonds remain in that catalog.

## Forced exterior wheel collar

Let the wheel center be o and rim a,b,c,d in cyclic order. At o the four high neighbors form C4. By the exact collar lemma in the octahedron proof, it has four exterior double ports, two X=(x1,x2) touching a,c and two Y touching b,d; and one z neighboring all four ports but no rim vertex.

At rim a, its high neighbor o has degree four in the link, with independent port set {b,d,x1,x2}. A high page count for ax_i would create an all-high face adjacent to the wheel, impossible by the exact surface-component hypothesis. Thus x_i has link degree <=3. The remaining B sites number at most four, and b,d each see exactly three among them (their links to o spend the fourth high page). They cannot see either x_i, by the actual link at o. If |B|=3, B is independent and the cut by the independent port set has zero defects. If |B|=4 and b,d miss distinct sites, the only possible B-edge joins the two missed sites, so the same cut has <=1 defect. Both are universally extensible. Therefore b,d miss the SAME site e_a, and the other three B-sites R_a are common to b,d. The B-graph has at least two edges, necessarily from e_a to R_a.

The rim edges ab and ad both have common-neighbor set {o} union R_a; hence the actual R_a sets agree around the entire rim, giving **one shared triple R** of external vertices. No member of R is adjacent to o. All R-spokes at any rim vertex are low: if ar had page count four, since r neighbors both b,d, the link degree-four induced graph would connect it to high b,d, creating extra high faces, contrary to our wheel component. Each r already sees b,d in a's link, so can have at most one further link neighbor.

In a's link put o and R on one side of a cut, b,d,x1,x2,e_a on the other. The only possible uncut edges are e_a-x1 and e_a-x2 (B edges cross; x1,x2 independent and neither sees b,d). Both must exist in a hostile link. Then e_a sees exactly two members of R: it sees >=2 as above, but three would give link degree five with its two x-neighbors. Call the remaining member r_a. The two R-sites neighboring e_a cannot meet either x_i, as each has degree <=3 already. The remaining r_a can touch AT MOST one x_i. Thus every rim vertex has exactly nine neighbors: the three internal wheel sites and six exterior sites. Its exterior reduced link is a star with center e_a, leaves x1,x2 and R minus r_a, together with an isolated r_a or a single extra edge r_a-x_i. At b,d use Y in place of X. **All other contacts are irrelevant to the reinsertion.** The actual exterior vertices e_a may coincide for opposite rim sites, and frozen edge colors may then be correlated; the proof treats them independently, which is stronger.

## Simultaneous repair for every outside coloring

Remove all five wheel vertices and legally color the rest by minimality. At o give all four exterior double spokes bit s_o, z-spoke opposite. At rim site i choose a bit s_i, color its two X/Y spokes and two R-minus-r_i spokes by s_i, e_i-spoke opposite. Let r_i's spoke be s_i unless we intentionally flip it. If its optional exterior edge r_i-x is present with frozen color c_i, a flip is mandatory exactly when s_i=c_i (a nonmandatory flip is allowed too). All triangles with one wheel vertex are now bichromatic.

Denote the four hub-edge colors by h_i and rim-edge colors by g_i. A hub edge o-i forces h_i=1-s_o if s_i=s_o and is unrestricted otherwise, since its external common ports are the two X or Y spokes. A rim edge i-j shares exterior R: choose g_i opposite every color which their two three-bit R spoke words have in common at the same position. This is possible iff there are not both common colors. The only remaining constraints are the four internal triangular faces (h_i,g_i,h_{i+1}) being nonmonochromatic.

Here is a two-case universal construction:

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

As independent finite replay, I tested all 9^4=6,561 rim registers (three r-sites, frozen edge absent/0/1) against all 2 choices s_o, 16 rim phase words, 16 rim-flip words, 16 hub-edge words and both options at each allowed rim edge. Every case extends; the number of feasible assignments in this restricted palette is between 78 and 1,126. The analytic two-case construction does not depend on the census.

Three cross-topic archive sources: [Chan–Pak marked middle gluing](https://github.com/eliottcassidy2000/math/blob/54a7d94f4891662894d66c83a17ed86184a63d35/research/chan-pak-asymmetric-middle-gluing-and-marked-three-count-recursion.md) for the single optional interface bit; [four-vertex pentagon signed-six stencil](https://github.com/eliottcassidy2000/math/blob/e0220cda5858512181ba794c2e5ad369958f50e3/05-knowledge/results/four_vertex_pentagon_quartet_atlas_20261206/SIGNED-SIX.md) for complementary short orbit repairs; [October metagraph port rigidity](https://github.com/eliottcassidy2000/math/blob/e0220cda5858512181ba794c2e5ad369958f50e3/05-knowledge/results/metagraph_port_rigidity_20261023/PROOF.md) for the fact that a marked cyclic cut needs exactly one additional correction.

This is a physical five-star reinsertion theorem. It removes the wheel entirely, even when its individual four-page hub edges do not meet a universal two-star test. The remaining all-high faces form triangles and diamonds; isolated four-page edges also remain. No unrestricted #151 claim.
