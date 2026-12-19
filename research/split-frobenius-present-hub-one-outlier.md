# Exact one-outlier cost with a present split-Frobenius hub

This is the complementary case to the [absent-hub one-outlier theorem](https://github.com/eliottcassidy2000/math/blob/6305d8201dae26e0d5e4a79180aa384fd061c4a5/research/hardy-split-frobenius-empty-hub-one-outlier.md). In the [binary-star model](https://github.com/eliottcassidy2000/math/blob/41139241094bb0fb0f825945cf5c8bd9a675f4d9/research/fermat-split-frobenius-diameter-two-star-center-classification.md), choose k≥5 distinct witnesses with distinct single missing directions, one of them at the hub, k−2 at its leaves, and one outside the radius-one ball. The sharp coordinate count is

```
even k: C(k,2) + 3k/2 − 3,
odd  k: C(k,2) + (3k−7)/2.
```

At k=6 this ties the intact diameter-two cost. At odd k the penalty against the intact hub is k−4. This covers one marked center shape, not all separated configurations or arithmetic descent.

## The forced bank

Translate the hub to zero. It lacks exactly one singleton, a; all singletons except a must be present. Call the unchosen but present leaf b, and let L be the k−2 chosen leaves. Their missing directions are never their own (the hub is present) or a (already assigned to the hub). If a chosen leaf i misses the direction of another chosen leaf j, then j must miss i, because the absent pair ij is their shared neighbor. Therefore among chosen leaves, every internally assigned missing direction is part of a reciprocal matching. The only other permitted label is b, used at most once.

If k is even, all chosen leaves must be matched, and the outlier's missing label is b. If k is odd, one chosen leaf d misses b, all others match, and the outlier's missing label is d: no other chosen leaf may miss d, since it would require reciprocity from d. Thus the forced union contains k words of weights zero and one, and all pairs except ab, all matched pairs, and additionally bd when odd. No other pair is unforced. The even and odd base counts are respectively C(k,2)+k/2 and C(k,2)+(k−1)/2.

## Outlier addition and attainment

A weight-two outlier forces at least k−3 new triples, because among its k−1 required neighbors at most two are singleton neighbors in the base. A weight-three outlier adds its own word and at least k−4 new four-sets, since at most three of its required neighbors are pairs. A heavier one already adds k new words, counting itself. Hence at least k−3 additions are unavoidable.

This bound is attained by a pair. For even k choose any nonmatched pair in L (which has at least four leaves); its missing direction is b. For odd k choose a pair bi with i in L other than d; its missing direction is d. The two singleton neighbors in these examples are present and the pair itself already belongs to the base. Add the required triples, all consisting of the chosen pair and an extra direction other than the missing one. No other pair sees more than one added triple, so each other pair has at most three neighbors in the union. Added triples have at most their three pair neighbors. The hub and chosen leaves preserve their original missing directions, as no pairs or singletons have been added. The unchosen present leaf b still lacks ab in the even case and bd in the odd case. Hence there is no full star.

As a hostile check, the full outlier census with the forced matching in the specified coordinates gives minima 14,21,28,37,46,57,68,81 for k=5 through 12, respectively; weight-three ties are absent at k=5 but occur from 6 through 12. The theorem uses only the universal lower count and the explicit pair, not the finite census.
