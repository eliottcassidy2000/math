# Arbitrarily many shared-gap Gilbreath selectors: a sharp exponential span

[Littlewood's two-selector construction](https://github.com/eliottcassidy2000/math/commit/36131bb43ba8fcb4acd766a76dfb5c3647d0257) gives four actual consecutive-prime windows at span 70. For the same shared-gap geometry with r selectors, any full prime cube has span at least exp((3/2+o(1))r). At the level of simultaneous admissibility that exponent is sharp, and assuming the [prime k-tuple conjecture for admissible linear forms](https://arxiv.org/abs/1311.7003) it is sharp for actual consecutive-prime cubes as well. This does not prove simultaneous prime realization unconditionally for general r.

## The forced primes

Fix r≥2, outer gap m, and internal displacements 0<d_i<m for i=0,…,r−1. The common anchors are 3im,(3i+1)m for 0≤i≤r. One optional site in band i is (3i+2)m ± d_i. All choices have first difference row (d_0,2d_0,d_0,…,d_(r−1),2d_(r−1),d_(r−1)); the payoff addressed here is making all choices compatible with consecutive primes.

Let P_r be 2 times the product of primes p≥5 with

    2p ≤ 3r+2  when p≡1 (mod 3),
    2p ≤ 3r+4  when p≡2 (mod 3).

Then P_r divides m for any full cube of actual prime windows. A start at 2 is impossible: for even m its anchor at m fails, and for odd m the anchor at 4m fails. Hence all starts and all prime anchors are odd, forcing even m. For p≥5 with p∤m, divide the anchor residues by 3m. They are the union of two cyclic intervals of r+1 residues at offsets 0 and 3⁻¹. They fill the circle precisely when r+1 is at least the larger of the two cyclic distances between the offsets. This is exactly the pair of inequalities above. When anchors cover, every possible window must contain p itself as one of its anchors. At most (p+1)/2 odd starts at most p are available, fewer than 2^r under the displayed inequalities. A start determines its mask, so no such full cube exists. The same coverage immediately forces P_r|m for a full admissible cube. Its span is (3r+1)m, and the prime number theorem gives log P_r=(3/2+o(1))r.

## Matching the exponent without a distinct shift modulus for each band

Let M be the product of primes ≤3r+2 that do not divide 3P_r; in particular M is coprime to 6. Take m to be the least positive multiple of 3P_r strictly larger than 6M, and take all displacements equal to d=m−6M. Then 0<d<m and both are divisible by six. This is a full admissible cube:
* At 2 or 3 every offset is zero.
* At p≥5 dividing P_r, anchors are zero and every optional offset belongs to {d,−d}, so even the entire union visits at most three classes.
* At primes dividing M, d≡m. Both optional residues in each band are already anchor residues, namely (3i+1)m and (3i+3)m. These anchors do not cover by the two-interval test (and if p happens to divide m they are all zero).
* At p>3r+2 each mask has only 3r+2 selected sites, fewer than p.

The prime number theorem gives log M=(3/2+o(1))r as well. Since m≤6M+3P_r, this construction attains the sharp exponent. To pass to actual consecutive primes conditionally, assign each excluded integer offset in the fixed span a distinct prime guard exceeding the span. CRT chooses a start residue making each guard divide its excluded offset. The selected linear forms on that progression are admissible: at guard primes the offsets of selected sites are distinct from their guarded targets, and elsewhere one just inverts the progression step. The prime k-tuple conjecture then gives infinitely many starts for that mask; past the guards all intervening sites are composite. Apply separately to all masks. This does not use the weaker theorem about finding some consecutive subtuple as if it promised a prescribed one.

## Exact local graph test, and small moduli

At any prime take the unhit residues of the anchors as graph vertices. Each selector contributes an edge between its two possible unhit residues, or a stub if only one endpoint is unhit; two equal unhit residues make a loop. A mask covering all residues exists exactly when the selectors admit a matching onto all unhit residues. Equivalently every connected component has at least as many usable edges (including stubs and loops) as vertices: a tree without a stub fails, otherwise root at a stub or orient a cycle and then orient the remaining tree edges outward so each vertex receives a different selector. Thus full-cube admissibility at p is exactly the presence of a deficient component, not a separate independence assumption about the prime choices.

Direct modular matching attains the forced m for r=2 through 6 with a common d. The (r,m,d,span) values are (2,10,4,70), (3,10,4,100), (4,70,8,910), (5,70,8,1120), (6,770,10,14630). These are exact minima for *admissibility*. Except for the separately witnessed r=2 span, they are not certificates of actual consecutive-prime cubes. No part establishes the leading Gilbreath wall from 2.