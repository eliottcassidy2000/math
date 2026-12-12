# Ideal Prouhet–Tarry–Escott pairs generate every active block composition

2026-12-12. [Hadamard's p4 support theorem and p5 pair construction](https://github.com/eliottcassidy2000/math/commit/093a4ecc056cf14d2e4b9d5ece715ca545ce02d6) and [Euler's six-pair filter](https://github.com/eliottcassidy2000/math/commit/874418aff97c713ba2cd33f1d95db4391fbfadf9) show how common entries create new matching cuts. The underlying rule works at **every degree d admitting a distinct-root ideal integer Prouhet–Tarry–Escott pair**. It gives all active compositions of d from a single seed, and in particular proves all 16 degree-five and all 32 degree-six active block patterns.

Here active block composition means lengths c_1+1,...,c_m+1 with positive c_i summing to d, and no singleton blocks interleaved between them. Leading or trailing common singleton parts can always be added after dilation. Arbitrary *interior* singleton padding is not claimed: the bridge constructed below can close the cross-profile open gap at its marked seam, although each individual profile is still strictly increasing.

## The interstitial common filler is forced by the two prefix sums

Start with strictly increasing lists a,b, each of length p=d+1, whose power sums agree through degree d but whose lists differ. This is a distinct-root ideal PTE pair in the [usual terminology](https://arxiv.org/abs/2304.11254). Their two monic root polynomials differ only in the constant. The derivative's p−1 critical points are real and distinct by Rolle. Each pair of corresponding roots lies in the same open critical interval, so both roots of index i precede both roots of index i+1. In addition, the [divided-difference monotonicity of lower sums](https://github.com/eliottcassidy2000/math/commit/30f35fab8d2af6cb7f8907522a1eb2216e2c0807) says
```
Delta_i = sum_(j<=i)(a_j−b_j),       1<=i<=p−1,
```
is nonzero and has alternating signs, because the derivative sign of the i-th lower sum alternates with i and one varies only the constant term.

For each i=1,...,p−2, insert a common number f_i as follows:
```
f_i = a_(i+1)+Delta_i    if Delta_i>0,
f_i = b_(i+1)−Delta_i    if Delta_i<0.
```
For example if Delta_i>0 then Delta_(i+1)<0 implies a_(i+1)<f_i<b_(i+1); the reversed sign gives the reversed strict interval. Hence each filler is strictly inside its corresponding matched-root interval, and all fillers are distinct from all original entries and one another. They are integers whenever the starting lists are integers.

After inserting all fillers into both profiles, at rank 2i each profile includes its first i original entries and all i−1 earlier fillers. In the positive-sign case the A side also includes a_(i+1), while the B side includes f_i. Those totals match by construction; the negative sign just interchanges the roles. Thus the expanded profiles cut into d blocks of length two with equal block sums. All their power sums through d still agree because precisely the same fillers were inserted. On this same seam, f_i is the first entry on the right in one list and the last entry on the left in the other.

## Delete bridges to merge adjacent pairs

Keep the bridges for desired group boundaries, and delete the common filler at every boundary to be merged. A group of c consecutive pairs then has length 2c−(c−1)=c+1; each of the removed entries was counted identically on both sides of every retained boundary. Therefore each group still has equal sums and the two lists still agree in all retained powers, yielding every active composition of d. There are exactly the prescribed matches: one more degree cut, together with the d−1 reported powers and total, would force equality by the [mixed chart theorem](https://github.com/eliottcassidy2000/math/commit/78cc5caca11a7c682e23895607132a23abf45ee3). Equivalently the minimum number of unequal proper prefix readings is d. All lists can be shifted by a common integer to be strictly positive, preserving the moments and cut agreement.

Thus existence of witnesses for all active compositions is **equivalent** to existence for the single-block composition, which is exactly the strict ideal PTE seed condition. This reduction does not assert existence of ideal integer pairs in every size, and does not resolve interior singleton padding.

## Explicit degree-five and degree-six receipts

For degree five use A=±{1,9,10} and B=±{5,6,11}. Their square sums and fourth-power sums on positive radii equal 182 and 16562. Odd moments vanish. The bridge list is (−8,−3,3,8); the common pair sums are (−19,−11,0,11,19). The p6 difference A−B is −604800.

For degree six take
```
A=(−50,−38,−13,−7,24,33,51),  B=−A (sorted).
```
The sum and the third and fifth moments of A are zero (direct integer check), so reflection also matches all even moments and completes degrees 1 through 6. The bridges are (−37,−20,0,20,37), and the common pair sums are (−88,−57,−20,20,57,88). The p7 difference A−B is 97772875200. This realizes the six pairs by a different mechanism from the binomial radii, and then realizes all their coarsenings.

A replay should delete every subset of bridges, check exact block sums and moments, and confirm that the resulting positive compositions are all distinct. There are 2^(d−1) subsets (16 and 32 respectively). The argument uses no search bound on the coordinates.


## Apply the bridge to archived ideal seeds through degree eleven

The distinct-root examples on p. 87 of [Peter Borwein's Prouhet–Tarry–Escott chapter](https://www.math.ucla.edu/~pak/hidden/Courses/Borwein-TEP.pdf#page=3) make this an integer construction through degree 9 and also in degree 11 (not a claim for degree 10). In particular The degree-six reflective seed above is already in Borwein's list; Euler's equal-spacing version instead used a different construction. The further seeds used in the replay are:

- d=7: ±{5,14,23,24} versus ±{2,16,21,25}.
- d=8: (−98,−82,−58,−34,13,16,69,75,99) versus its negation, sorted.
- d=9: ±{99,100,188,301,313} versus ±{71,131,180,307,308}.
- d=11: ±{151,140,127,86,61,22} versus ±{148,146,121,94,47,35}.

I checked the seed identities with exact integers and enumerated every deletion subset for degrees 5,6,7,8,9,11. The numbers of distinct active compositions were 16,32,64,128,256,1024, respectively. For instance the degree-eleven bridges are (−143,−124,−91,−56,−26,26,56,91,124,143). The replay verifies increasing lists after every deletion, all retained equal block sums, and that the sum of block lengths minus one is the claimed degree. The top unchecked power differs in each seed. Equal lower powers after deletion follow separately because each added or deleted value is common. These computations verify the concrete builds; the argument with alternating prefixes is the all-degree implication. Arbitrary interior singleton padding remains outside its scope.
