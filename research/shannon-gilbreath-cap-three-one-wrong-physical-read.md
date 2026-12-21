# Cap-three physical gates with one wrong read: exact retained bank and fixed budget

Extend [Erdos's error-free physical read theorem](./erdos-gilbreath-cap-three-physical-gate-read-budget.md) and the half-chart error/erasure work. Take a dyadic horizon T=2^r, r≥2. At cap three in the single-spike binary-background model, the eligible initial tapes are zero and the T one-impulse Newton tapes. The latter are indexed by a subset k⊆[r]; physical query at index i answers 1 iff k⊆i. Write C=[r]\k and S=[r]\i; the same query is 1 iff S⊆C. No physical site may be read twice.

We ask which impulse tapes a strategy can guarantee survival on despite one adversarial wrong report. Outputting the matched Newton impulse is necessary for survival of that impulse, and the zero tape is accepted by every matched tail. Thus distinct guaranteed impulses must have disjoint possible transcripts.

## Maximum robust bank, exactly

For two impulse codewords indexed by C,D, the Hamming distance of their full physical words is
d(C,D)=2^|C|+2^|D|−2·2^|C∩D|.
If d≤2, their radius-one balls intersect. No adaptive strategy without rereading can distinguish them robustly: the common full corrupted word can answer every query. Conversely if d≥3 throughout a selected bank, reading all physical bits and nearest decoding suffices.

**The maximum number of robustly retainable impulses is 2^r−r, attained uniquely by taking C=∅ and all |C|≥2 for r≥2.** The omitted singleton layer consists of r mutually conflicting words (distance2); the empty word C=∅ has distance1 to each singleton. A singleton C={a} also conflicts with every two-set D={a,b}, distance2. All |C|≥2 are pairwise at distance ≥3, and their distances to ∅ are ≥3. If no singleton is chosen, the displayed bank is the full possible one. If one singleton is chosen, at least r−1 other singletons, the empty label, and r−1 two-sets must be dropped, losing at least 2r−1 labels rather than r. This proves optimality and uniqueness.

The zero gate tape can always be retained separately (not necessarily identified), so the largest guaranteed-survival bank has 1+2^r−r initial tapes. This is a worst-case error guarantee, not an average noise probability.

## Exact fixed physical-query cost

To correct one wrong report within the optimal bank, a fixed bank must have restricted minimum distance at least three. The full impulse label ∅ and a label {a,b} differ only on three sites: queries S={a}, {b}, {a,b}. Thus *all three* must be read for every pair a,b. The exact necessary count is r+binom(r,2).

It is sufficient. For ∅ versus |C|≥2 the singleton and pair queries already give ≥3 differences. For distinct C,D with both sizes≥2, if the symmetric difference has at least three elements their singleton reads suffice. If difference size one, the larger label adds |smaller|≥2 pairs to the single singleton difference. If difference size two, at least one pair distinguishes the sets (both sets have size≥2), in addition to their two singleton differences. Hence the necessary bank always corrects one error. Reading the query S=∅ is unnecessary (constant one on all impulses). The true zero tape may be mapped arbitrarily to a retained impulse, which still survives.

## Adaptive no-reread budget: 2r−1 to 2r

A lower bound is 2r−1. On the all-zero transcript for label C=∅, a successful strategy must query some singleton S={a}, otherwise the label {a,b} has at most one differing answer for every pair. At the first queried singleton a, supply a false positive, and otherwise zeros. This is a valid one-error transcript for ∅. For every b≠a, label {a,b} agrees at a and differs only on the two other positive sites {b} and {a,b}. Both must be queried by the time the strategy returns ∅, since if only one is read the alternative can match using its own one lie. Thus the transcript has at least 1+2(r−1) queries.

An upper bound is 2r. Read every singleton, yielding provisional A.
- |A|=0: only ∅ is possible.
- |A|=1: either ∅ or A plus one other site. The one error is spent; ask each pair containing the sole A site.
- |A|=2: either A or A plus one outsider. For each outsider query its pair with one anchor in A. If positive, confirm with the other anchor: a genuine addition answers both positively, whereas a false positive on the unchanged A cannot recur.
- |A|≥3: first run the same outsider tests (two anchors). If none is positive, the true set is A or A minus one element. Read the |A| edges of a cycle on A: in the deletion case exactly the two edges incident to the deleted vertex vanish, since the one lie was spent at the singleton stage; in the unchanged case at most one edge vanishes. This identifies the set. The total is r+(r−|A|)+|A|=2r, or less if an outsider is found.

Thus one wrong physical read changes the error-free exponential advantage into an exact quadratic fixed budget but still a linear adaptive budget, even though zero acceptance remains free. The remaining one-read gap for general adaptive r is not claimed resolved; the r=2 case is exactly three. This is a certified-lane information theorem, not a claim on actual prime gaps.
