# A bounded strict gap tape needs quadratically many excess signs

The [exponential gap proof](https://github.com/eliottcassidy2000/math/blob/dee6ab90de782b15e2d49809e3415338a4606d64/research/ramanujan-gilbreath-minimum-sign-exponential-gap-fence.md) applied to a clean run of entire rows counts only one defect per broken row. Localize it to disjoint cones instead. In any strict positive even-gap tape of width P and largest gap at most G, put
```
K = floor(log2(G+4)) − 2,
W = 2(K+1),
m = floor(P/W).
```
Then there are **at least m(m+1)/2 negative comparisons on odd forward heights**, after either choice of tape orientation. For a strict dyadic zero-mixed reference at any fixed single rank, its excess minority-sign count over the exact rank minimum is at least this large. In particular, the example P=1,048,576, G=1000 forces at least **2,147,516,416 excess signs** rather than the earlier 65,536 from the row-only test.

## Local contradiction and packing

Every entry of the absolute-difference triangle in gap units is at most G, since the absolute difference of two nonnegative entries is at most their maximum. A width-W subtriangle started at any even forward height is itself a strict positive even tape. If all its locally odd comparison rows were positive, the same disjoint-pair induction would force a source entry at least 2^(W/2+2)−4 = 2^(K+3)−4>G. That induction does not assume dyadic W; it only uses positivity and the existence of its indexed cells. The even starting height keeps the parity of all locally odd comparisons the same as global forward parity.

Use horizontal layers starting at heights 0,W,2W,...,(m−1)W. At height aW take m−a consecutive nonoverlapping source blocks of width W. Their subtriangles have disjoint gate sets inside a layer; distinct layers also have disjoint gate sets, since the last comparison in a subtriangle is W−1 rows above its base. Each cone charges at least one distinct odd-height negative. Summing the count of cones proves the bound. This proves a packing lower bound, not optimality.

For a zero-mixed tape the mandatory signs attaining the exact budget lie only on even forward rows: the earlier forced alternations and the rank-zero bottom-pair costs are disjoint and even. A negative comparison on an odd forward row therefore costs one unit above the exact minimum. Orient the tape so the minority comparison signs are negative before applying this budget comparison. Reversal preserves strictness, gap bound, single rank and zero mixed span (it reflects gate addresses and reverses each comparison sign). The proof does not apply to weak tapes with zero entries.

**Transfer and limit.** The [overlap slack result](https://github.com/eliottcassidy2000/math/blob/96bd80d738e41e51586fce3a26917879a01cb6df/research/gilbreath-minimum-sign-exponential-overlap-slack-fence.md) gets a stronger gap lower bound at the exact full-rank budget by sharing a row's weighted constraints without double charging. Here disjointness is used in the opposite direction: count how many paid defects are necessary at any rank and a fixed gap cap. It is the same methodological distinction as the archive's [actual positive support versus inverse-section counts](https://github.com/eliottcassidy2000/math/blob/cdcc409d924ed2042443d988892ffef0ced4ce71/04-computation/experiments/inverse_predecessor_sections_20261005.py). The [exact width-2^21 octic witnesses](https://github.com/eliottcassidy2000/math/blob/15a556869c3ce74709621c86a16e3112301bdd51/research/gilbreath-octic-two-shapes-width-2097152-rounded-prefix-sparse-repair.md) are frozen flip subsets, and this strict realized-gap obstruction neither rejects them nor decides their earlier width.
