# The exact cost of one witness leaving an empty Hamming hub

In the [binary split-order star model](https://github.com/eliottcassidy2000/math/blob/41139241094bb0fb0f825945cf5c8bd9a675f4d9/research/fermat-split-frobenius-diameter-two-star-center-classification.md), choose k≥5 centers with distinct single missing directions. If k−1 centers are leaves of an absent common hub and the remaining center lies outside its radius-one ball, the sharp word count is **C(k,2)+2k−4**. Moving one witness outside the empty-hub star costs at least k−4 more than keeping all k leaves. This classifies a restricted model, not global arithmetic descent.

Translate the hub to zero and call the absent leaf direction h. Each of the k−1 chosen singleton leaves must miss its own direction (the hub is absent). Together they force a base B containing those k−1 singletons and all pairs. The outlier must miss h.

A weight-two outlier already lies in B but has at most two neighbors in B. A weight-three outlier lies outside B but has at most three neighbors in B. A heavier one and all its neighbors lie outside B. In all cases k−3 or more new words are forced. Equality requires a pair or triple avoiding h. Both shapes work: for a pair center, any other pair has at most one new triple neighbor, and each new triple has only its three pair neighbors. For a triple center each new four-set sees only that triple, and each pair sees at most one triple in addition to its two leaves. The chosen center is missing h; original leaves lack the hub in both constructions. Thus no full star appears.

Exhausting candidate outliers for k=5,…,13 checks 15,908 unions consistent with the missing label and gives exactly C(k,3) minimizing outliers at each k, namely C(k−1,2) pairs and C(k−1,3) triples avoiding h. The check does not enumerate all center configurations.

In the marked tournament chart each coordinate is a free chord. The empty hub is a forbidden base chord assignment, and the centers are near-complete one-chord resampling stars. Forgetting labels or the chosen Hamilton spine need not preserve the cost.
