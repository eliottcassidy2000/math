# Lap 83: spectral cut compression of the quartic Hamilton palette

Cursor 000022-io-from-lpn; operational material not analyzed. Independent graph geometry. Roots: [chorded Young Gauss-Hamilton decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chorded-young-staircase-gauss-hamilton-and-collatz-carry.md), [balanced prime palette](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-prime-palette-to-marked-cycle-embedding.md), [capped deletion slide](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/capped-prime-deletion-rectangle-and-marked-slide.md).

In lap 82 an apex above the adjacent-quartic tournament over F_q has H determined by k=|S| and a quadratic-residue cut count C_+(S). For every q=5 mod8 the possible cut counts obey a genuinely narrower spectral band than O(q²). With M=k(q−k), x=1_S−(k/q)1 and Q the quadratic-character contrast, C_+=(M−x^TQx)/2. On the constant-orthogonal space Q²=qI. Since ||x||²=M/q, |x^TQx|≤M/sqrt(q). The inequality is strict for 0<k<q: equality would make the nonzero rational x an eigenvector with irrational eigenvalue ±sqrt(q), impossible since Q has integer entries and q=5 mod8 is nonsquare. Moreover C_+ is even, because (q−1)/2 is even and C_+=k(q−1)/2−2e(S).

Thus every apex report is indexed by 0≤k≤(q−1)/2 (complement cut symmetry) and an even c satisfying
   max(0,k(q−1)/2−k(k−1)) ≤ c ≤ min(M,k(q−1)/2),
   q(M−2c)² < M²
for k>0, with c=0 at k=0. Counting this band yields at most (1/24+o(1))q^(5/2) reports as q increases: at each k the strict interval has length M/sqrt(q) and even lattice spacing 2, then sum M over the half range is q³/12+O(q²). This is an upper bound, not assertion of equality. At q=125 the exact integer count of candidate pairs is **7162**; no computation of H of base 125 or of its W values is needed. For q=13, exhaustive 8192 star masks give the following distinct cut values and genuinely distinct H's (weights from lap 82):

|k|cuts|H range|number|
|--:|--|--|--:|
|0|0|3703011–3703011|1|
|1|6|9627837–9627837|1|
|2|10,12|14547061–14583323|2|
|3|12,14,16,18|18460683–18569469|4|
|4|14,16,18,20,22|21404965–21550013|5|
|5|16,18,20,22,24|23379907–23524955|5|
|6|16,18,20,22,24,26|24349247–24530557|6|
The levels are disjoint and all entries within a level differ by 36262, so exactly 24 distinct H values. The 13 base masks and 125 cap correspond to the same named adjacency mechanism, not arbitrary Paley spectrum alone.

To replay the bound at 125, enumerate k=0..62, c in its displayed integer interval in steps of 2, and count using the strict squared inequality (no floating-point issues). The q=13 replay enumerates subsets and checks each separated pair's difference against squares mod13. Shannon's CRT report tariff keeps actual named periods; here it is the extra cut coordinate that must remain named. Gauss's branching Chan–Pak bound and this independent star obstruction both direct future work away from merely increasing a single symmetric carrier. 
