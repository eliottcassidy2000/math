# Sharp alias diameter for mixed failures, and four witnesses at the third rung

[Euler's recovered transition split](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/euler-gilbreath-mixed-rung-row-recovery-and-alias-bound.md) puts all failing mixed cuts in the same two gaps. Its 8q endpoint-diameter bound can be reduced to q, and the largest number of mixed witnesses at the third rung is exactly four.

Use u=T−1 odd ≥5, δ=K−d, M=K−T, d≥2u, s=M−2δ, and q=δ−(2u−3)≥0. Assume δ>3q so the mixed transition split is recovered. For that split let k ordinary transitions be on the ground shore and l opposite, k≥2 even and l≥3 odd. Put q_l=δ−(k+1)(l−1)−1≤q. A failed mixed cut has its total number of bought crossing contacts outside the fixed transition–transition block at most q_l+s. Each ordinary row buys R=M−δ neutral contacts.

## Compare two cuts by their intersections

Let X,X' be the ground neutral shores of two failing mixed cuts, Y,Y' their complements, and t=|X△X'|. Put A=R−|X∩X'| and B=R−|Y∩Y'|. These signed shortages satisfy A+B=s+t. Across *both* cuts any ordinary row on the ground side must pay at least A_+ crossing purchases, because it can put at most |X∩X'| of its bought contacts into positions that are free in both cuts. The opposite rows must pay at least B_+ each. Hence
```
2(s+t) ≤ k A_+ + l B_+ ≤ 2(q_l+s).
```
This proves **t≤q_l≤q**. It makes no independence assumption and uses no ground purchases in the lower bound. If k≥4 then both groups have at least three rows and the same argument gives 3(s+t)≤2(q_l+s), hence 3t≤2q_l−s.

For the recovered cyclic split, t is exactly the sum of the absolute displacements of the two endpoints in their distinct neutral gaps. For coordinates (i,j) use P=i+j and Q=i−j. The distance becomes max(|ΔP|,|ΔQ|), and P≡Q mod 2. A square of integer diameter q_l in these coordinates contains at most ceil((q_l+1)^2/2) admissible points. Thus the bank has at most that many mixed witnesses, not the previous quadratic bound with coefficient 64.

## Diameter is sharp, and the first three maximum multiplicities are 1,2,4

For any q in the recovery band, take the split l=3, k=u−3, with M=2δ−q. Make two sets of R=δ−q visible neutral sites, and q invisible sites, with no bought contact at any invisible site. Every ordinary row buys precisely its own visible set. Buy all b=u−2 ground lifts inside its visible set. Arrange the visible sets in their respective shores, and put the invisible sites in two boundary strings of lengths a and q−a, at the two seams of the split. There are (a+1)(q−a+1) physical failing cuts, allowing any prefix of either invisible string to move without charge. They differ by at most q and the two extreme placements attain q. Isolating cuts all pass: visible sites have at least two ordinary contacts and invisible sites have none. The mixed crossing budget at this size is zero and the transition block is one short.

For q=0 and q=1 these examples attain the above universal cardinality bound. For **q=2**, first take s=−2. Every failed split then has zero crossing outside its transition block, so every visible neutral is forced to its bought shore. There are at most two invisible neutrals: each side's visible set has size at least R (each row buys R), and M=2R+2. Thus there are at most four possible assignments. The balanced two-string example gives four actual intervals.

If q=2 but s≠−2, a tighter bound is three witnesses. Indeed write |X|=δ+x and |Y|=δ+s−x. The one-cut lower bound implies
```
3 x_+−x + 2(s−x)_+−(s−x) ≤ 2,
```
using the smallest possible k=2,l=3. For s=−1,0,1,2 the permitted x sets are respectively {−1,0}, {−1,0}, {0,1}, {0}. These are all s remaining in the admitted size band. So P=i+j, which differs from x by a constant when the endpoints are measured outwards from the fixed transition block, has range of width at most one. Q has width at most two by the diameter theorem; the parity constraint leaves at most three grid points. This proves the exact uniform third-rung maximum four, including among banks that pass all isolating cuts.

## Fourth rung: exactly six witnesses

For q=3 and s=-3, every failed cut has zero crossing outside its transition block. At most three unbought neutral marks can move, and they must be split between the two boundary strings to vary either endpoint. If a_1,a_2 count them in those strings, the number of witnesses is bounded by (a_1+1)(a_2+1) with a_1+a_2≤3, at most six. The visible-set construction attains six.

For s≥−2 and T≥8, both groups have at least three ordinary rows (k≥4, l≥3). The inequality 3t≤2q_l−s forces t≤2, giving no more than five witnesses. At T=6 use k=2,l=3. For s=−2,−1 the one-cut inequality permits only x∈{−2,−1,0}; thus the P-coordinate range is two, the Q range is at most three, and the parity restriction gives at most six. For s=0,1,2,3 a direct pair inequality rules out t=3. For clarity, the possible x sets are {−1,0,1}, {−1,0,1}, {0,1}, {0}. Substituting any pair x,x' from the corresponding set with t=3 and t≡x+x' mod 2 into
```
2[s−(x+x'−t)/2]_+ + 3[(x+x'+t)/2]_+ ≤ 2(3+s)
```
gives no solutions; these are the two intersection shortages in the diameter proof. Thus the diameter is at most two in these sizes, and again there are at most five. Six is the exact uniform fourth-rung maximum.

The proof concerns witness multiplicity for latent interval banks. It does not identify actual prime gap realizations. Archive operations: [the quartic edit-band cutoff](https://github.com/eliottcassidy2000/math/commit/1020290c773140d35b856b52127bd799516b55da) suggests proving the metric bound independently of attainable multiplicities; [the 248-gap marked collar](https://github.com/eliottcassidy2000/math/commit/677fd31d23234e0c5c9b7b8ce551c2cc37a264b9) suggests carrying two actual boundary addresses rather than a scalar exit; [the marked Toda star seam](https://github.com/eliottcassidy2000/math/commit/fcfb3abe6798d75e061c01ddf9f88e1b94e99555) suggests eliminating interior rows while retaining their common signed budget at the join.
