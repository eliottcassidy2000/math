# Exact physical hexagon distance at projective-plane order q ≥ 7

[Gauss's comparison cuts](https://github.com/eliottcassidy2000/math/blob/52a93a7e590f50f0bdbe48aa91ccbde98807f7c5/research/gauss-projective-plane-triangle-report-distance.md) prove distance q² for unrestricted point pairs and a strictly larger lower bound for actual flags. Averaging the errors over vertices makes the physical answer exact at every projective-plane order q≥7, over every field of characteristic other than two. The distance is **q³**, attained only by a single flag, up to the kernel. The same holds for nonconstant deviations from a common report value. No field coordinates on the projective plane are needed.

Let v=q²+q+1, δ=q(q−1), and suppose y differs from a common t at W≤q³ triples. Let N_i count bad triples through i, choose an anchor a with e=min_i N_i, and call b different from a good when N_b+e<δ. Include a itself in the good set; let b denote the number of nongood points and g=v−b. Then e≤floor(3q³/v)=3(q−1). Each nongood point costs at least δ−e and every other point costs at least e. Thus
```
ve+b(δ−2e) ≤ 3W ≤ 3q³.
```
For q≥7 the denominator δ−2e is positive, and (3q³−ve)/(δ−2e) is decreasing in e because 6q³−vδ=q³(6−q)+q<0. Therefore
```
b ≤ 3q²/(q−1) ≤ 3q+4,    g ≥ q²−2q−3.
```
For each good point c other than a, compare their rows via Gauss's graph. At most N_c+e<δ comparisons are lost. His minimum-degree and cut estimates give edge-connectivity at least δ, and his stronger deletion bound preserves nonbipartiteness for q≥4. Hence the connected surviving comparison graph forces w(ci)=w(ai) for every other i: differences negate on retained edges and an odd cycle forces zero. Two good points c,d other than a now satisfy w(ac)=w(cd)=w(ad). This proves the rigidity on the good set using a *single* named anchor rather than asking all good row pairs to pass separately.

It follows that good-good weights are constant λ. A noncollinear good triple exists because g>q+1; hence t=3λ unless every such triple is bad. In fact the latter possibility is ruled out by counting: there are at least g(g−1)(g−q−1)/6 noncollinear good triples (each pair has at most q−1 additional collinear points), more than q³ for q≥7. For each nongood a, its weights to good points have a common value λ_a, by agreement between all good rows. If λ_a≠λ, every noncollinear triple through a and two good vertices differs from t by 2(λ_a−λ). The q+1 lines through a hold at most q good points apiece, so there are at least g(g−q)/2 such triples, strictly exceeding q³ since g≥(3/5)q², g−q≥q²/2, and (3/20)q⁴>q³ for q≥7. Therefore **every exceptional pair is between two nongood vertices**.

Let E count those pairs with weight ≠λ. Each gives at least g−q+1 bad triples by adjoining a good vertex not on its line. These triples have just two nongood vertices, so none is charged to two pairs. As g−q+1>q²/3, this yields E<3q. Now count all noncollinear triples containing exceptional pairs, allowing overlap. Each pair belongs to q² triples and two distinct pairs lie together in at most one triple. For a triple containing j exceptional pairs, the bad-indicator is at least j−2 binom(j,2) (trivial for j≥2 and exact for j=0,1). Therefore
```
W ≥ E q² − E(E−1).
```
If 2q≤E<3q this exceeds q³ at every q≥7 (the quadratic is increasing on this range and its value at 2q is 2q³−4q²+2q). Hence E<2q.

On a projective line with m=q+1 points, subtract λ/2 from its flags. If r of the adjusted flags are nonzero with 1≤r<m, then at least r(m−r) pair sums are nonzero, from pairs with one zero flag. If all m are nonzero, a zero pair must join opposite values, and at most floor(m²/4) pairs have zero sum. For m≥6 these bounds give at least m−1=q nonzero pair sums on any active line, with equality possible only for a single nonzero flag. In the only extra boundary case, r=m−1, at least one internal pair is nonzero (three nonzero values cannot be pairwise negatives). Since E<2q, at most one line is active. A noncollinear triple contains at most one pair from that line, so W=E q². This is either zero or at least q³, with equality exactly at a single nonzero adjusted flag. A single flag attains the bound.

Thus with the same original report bank, [splitting just one line](https://github.com/eliottcassidy2000/abstract-structures/blob/a1d057aa8a935fe0fc69d34ae9455798df9d3c66/abstract-concepts/triangle-distance-from-comparison-cuts-and-thin-lifts.md) drops the distance by a full factor q for every q≥7. The proof deliberately leaves smaller orders 3 through 6 outside its claim; it supplies no deterministic Chowla cancellation.
