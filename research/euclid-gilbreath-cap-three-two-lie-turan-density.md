# Two wrong Gilbert–Gilbreath gate reads: the missing tetrahedron prices the fixed bank

Use [Shannon's maximal cap-three robust bank](https://github.com/eliottcassidy2000/math/blob/ed61cc28e4c5f3ad07fc7c4b5f4edbd569c607a8/research/shannon-gilbreath-cap-three-many-wrong-physical-reads.md). At dyadic horizon T=2^h this is single-boundary-spike tomography, not the unrestricted integer-height or prime-gap array. For two wrong reads and h≥9, the maximum-size retained set of complemented impulse labels consists of every C⊆[h] of size at least three, and one tiny label ∅ or a singleton. The physical query S asks for the bit 1[S⊆C]. The all-zero gate tape is distinct from label ∅ and is automatically accepted, not a separate label the decoder must distinguish.

**Result.** On any of these maximal retained banks, the optimal nonadaptive number of physical reads for two lies is
```
(1 − π(K4⁻) + o(1)) · binom(h,3).
```
Here K4⁻ is three triples on four vertices. Substituting the [Balogh–Lidický–Pfender–Volec theorem](https://hexagonmath.org/pdf/2612.00285v2) (also [Jeong–Park–Yang](https://hexagonmath.org/pdf/2612.01018v1)) makes the coefficient **5/7**. We use the published formal-result statements; we did not rerun their Lean certificates. The exact reduction to the extremal density below does not depend on trusting a value for it.

## The upper bank

Read every singleton and pair query, and choose a triple bank whose complement H⊆binom([h],3) maximizes the number of missing queries subject to being K4⁻-free. Do not query larger sets. Minimum Hamming distance five corrects two lies.

- Empty label versus any label of size at least three differs on at least six singleton/pair bits. If the chosen tiny label is a singleton instead, the hardest case is a 3-label containing its point: two singleton queries and three pair queries differ. If it does not contain that point there is already a larger margin.
- Incomparable large labels differ on six low queries: choose x exclusive to the first and y exclusive to the other, and for each take its singleton and its pairs with two other members of its own label. The two three-query lists are disjoint.
- Nested large labels differing in at least two elements similarly give six distinct low queries by pairing each new element with two old ones. If they differ by one element x, there are already at least four low differences. Take any three old elements Y⊆C. At least one triple {x}∪Z, Z a pair in Y, must be queried: otherwise those three missing queries form K4⁻ on Y∪{x}. Thus at least five differences remain.

The size is h+binom(h,2)+binom(h,3)−ex(h,K4⁻). With all low queries and no larger queries this condition on the missing triples is also necessary.

## The unrestricted fixed lower bound

The same necessity does not immediately hold if larger queries may be read. But if a four-set U spans three missing triples, those three share a point x. The two retained labels C=U\{x} and U differ only at queries containing x and contained in U. At most four singleton/pair reads distinguish them. If the three possible triples containing x are all omitted, the four-set query U itself is mandatory. Thus every bad four-set consumes its *own* read, which cannot repair a different four-set.

The upper construction spends O(h³) reads, so an optimal fixed bank has only O(h³) bad four-sets. Sample a uniformly random q-subset of coordinates. Its expected missing-triple density is that of H, while its probability of containing a bad four-set is O(q⁴/h). Hence
```
|H| / binom(h,3) ≤ ex(q,K4⁻)/binom(q,3) + O(q⁴/h).
```
Take h→∞ at fixed q and then q→∞. This proves the unrestricted lower bound even if low queries are omitted or high queries added. With the cited finite bound ex(q,K4⁻)≤(q³−q)/21, choosing q around h^(1/5) gives the explicit lower error O(h^(−1/5)) in the normalized coefficient. The 5/7 law is a fixed-read theorem; no adaptive optimum, prime independence or leading-wall proof is claimed.
