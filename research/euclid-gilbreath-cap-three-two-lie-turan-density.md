# Two wrong Gilbreath gate reads: the missing tetrahedron prices the fixed bank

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

## One more flagged erasure: the saving becomes a Steiner packing

For two wrong reads **and one announced erasure** the required distance is six. The full retained families with every high label and a tiny label are still legal. (Maximality follows from the same upper-shadow count, now requiring distance six.) Let P(h) be the maximum size of a 3-uniform packing in which no pair lies in two chosen triples. With the empty tiny label, when all singleton/pair queries are present the exact optimal number of reads, even allowing arbitrary larger queries, is
```
h + binom(h,2) + binom(h,3) − P(h).
```
With an arbitrary fixed bank not required to retain the low queries, the same expression holds up to O(h). In particular, for either tiny-label choice the asymptotic budget is
```
binom(h,3) + h²/3 + O(h).
```

For nested labels U minus x and U, with U of size four, at least two of the three potential triple differences are needed if U itself is not read. If U contains three or more missing triples, some x sees all three missing (the three faces of a four-set share a vertex), and even reading U gives at most five differences. Thus such U never occurs. Any U with exactly two missing triples forces a read at U: choose a common x of the two triples. Restore one of its missing triples for each such four-set, if it still has two missing at that stage. This costs at most the number of forced four-set reads, and leaves a packing of missing triples since any pair contained in two triples would give exactly such a four-set. This proves the exact lower bound with all low queries, without assuming that four-sets are disallowed. The matching upper construction reads the complement of a maximum packing and all low queries. The distance proof from the two-lie result applies, now using at least two available triples in the one-added-element case. For the singleton tiny label, use a packing on the other h−1 coordinates: all triples linking the singleton to two others are then read, which ensures six distances to the containing 3-labels.

Allowing deliberate holes among low reads only changes the budget by O(h). For the empty tiny label, each 3-label has seven distinguishers in total, so two omissions may never lie in the same triple. Omitted pairs must be a matching; an omitted singleton precludes every omitted pair and every other singleton. For a singleton tiny label, every query except possibly that singleton is needed in the singleton/pair layers because its comparison with any containing 3-label differs on exactly six sites, all mandatory. Finally P(h)=h²/6+O(h) by the pair-count upper bound and Kirkman's Steiner triple systems of orders 1 or 3 modulo 6 ([existence theorem and constructions](https://webspace.maths.qmul.ac.uk/p.j.cameron/design/encyc/sts/m/)), placed on a subset of size h−O(1). Thus one erasure changes the number of safely omitted triple reads from order h³ to order h². This is still only the fixed boundary-spike read model.

## Exact mixed-fault sharpening: even omitted low queries cannot improve the canonical optimum

For h≥9 the optimum for distance six on the empty-label bank is exactly h+binom(h,2)+binom(h,3)−P(h), without restricting the sizes of queries or requiring all low queries. On the maximal bank with tiny label {s} the separate exact optimum is h+binom(h,2)+binom(h,3)−P(h−1)−1, never cheaper.

For the empty-label bank, suppose q pair queries are omitted. They form a matching, there is no omitted singleton, and all triples containing an omitted pair are read. Fix such a pair xy. Each missing triple xab forces the four-set xyab to be read: compare labels yab with xyab by adding x. There are only three readable singleton/pair distinctions (pair xy is absent), and at most two readable triple distinctions (xab is absent). Thus without the four-set query the distance is at most five. The four-sets charged by different omitted pairs are disjoint: if a four-set contained two omitted matched pairs, all its triples would contain an omitted pair and would already be read. Within a chosen omitted pair, restore every missing triple containing one selected endpoint. Distinct such triples charge distinct four-sets. Perform this for each pair. The remaining missing triples avoid q coordinates. Use the preceding four-set exchange wherever two missing triples still share a pair; none of the already charged four-sets can need a second charge, because before this operation it could contain at most the two candidate missing triples xab,yab and one endpoint has now been removed. The net savings versus all singleton/pair/triple reads is at most q+P(h−q).

This is at most P(h) for h≥9 and 1≤q≤⌊h/2⌋. Indeed maximum packings have leave at most h/2+1 for h≥9 ([Schönheim's exact packing theorem, as used in the published leave analysis](https://combinatorialpress.com/article/jcmcc/Volume%20024/vol-24-paper%207.pdf)). Consequently
```
P(h)−P(h−q) ≥ [q(2h−q−1)/2 − h/2−1]/3 ≥ q
```
for h≥10: the difference after subtracting q is increasing on 1≤q≤h/2 and nonnegative at q=1. At h=9 the leave is zero. If a singleton is omitted, there are no omitted pairs, and no missing triples can touch its coordinate. The same four-set exchange bounds the savings by 1+P(h−1)≤P(h).

Finally, on the bank with tiny label {s}, comparison to each 3-label containing s forces all singleton/pair reads except possibly {s}, and all triples through s. The exchange bound is therefore 1+P(h−1). For equality omit {s} and a packing of triples not containing s. If a distinguishing singleton s was used in a low-query argument, replace it by a triple in the label containing s, also containing s: such triples are all read. In the sole nested case adding s to a label of size at least three, the three pairs and three triples involving s already give six distinctions. Comparison to the tiny label itself either has its six forced distinctions (containing s) or at least six low distinctions away from s. This proves the claimed separate optima.
