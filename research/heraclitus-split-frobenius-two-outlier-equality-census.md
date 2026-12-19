# Equality census for two outliers from an empty Hamming hub

[Hardy’s one-outlier analysis](https://github.com/eliottcassidy2000/math/blob/6305d8201dae26e0d5e4a79180aa384fd061c4a5/research/hardy-split-frobenius-empty-hub-one-outlier.md) and [Riemann's two-outlier result](https://github.com/eliottcassidy2000/math/blob/ad416372d41179cd3ac82e485b0f04b3c77fcc82/research/riemann-split-frobenius-empty-hub-two-outliers.md) give sharp word counts. The next invariant is *which* configurations attain the two-outlier bound. For a fixed absent hub and named missing directions h,g, the exact number of optimal **ordered witness pairs** is **12·binom(k−1,4)**, for k≥5. This counts witness pairs, not unmarked word sets; no claim about unrestricted large-k minima or arithmetic Frobenius descent.

## Equality constraints

Use subset coordinates with the absent hub ∅ and write A for the k−2 named leaf directions other than h,g. The leaves force B consisting of singletons in A and all pairs except {h,g}. A designated outlier forces itself and all one-flip neighbors except the neighbor in its missing direction. Riemann's bound says the two outliers must add at least 2k−7 words outside B. An individual cheapest outlier adds k−3 words. For the h-outlier these are:
- a pair within A, or
- a triple avoiding h (which may initially contain g).

A triple containing h is not legal because removing h gives a forced pair in B. A weight-four-or-more outlier costs k, and the pair {h,g} also costs k. The *only* next-cost possibility (k−2) is a mixed pair {g,a} with a in A. The same facts hold with h,g interchanged. Two different closed balls meet in at most two vertices. So if an optimum used a next-cost pair, the other outlier would have to be individually cheapest and share two new words with it. This is impossible: a cheapest g-triple avoids g and cannot be adjacent to {g,a}, while a cheapest g-pair lies in A and can share at most a new triple; its other common neighbor is an old singleton. All equality cases therefore use two individually cheapest outliers with one common new word.

## The three equality shapes

1. Two pairs in A share one direction. Their common new word is their union triple.
2. A pair in A lies in the other triple. The common new word is the triple itself. The triple must avoid both h and g: avoiding its own missing direction is necessary, and adding the other special direction to the pair would supply that pair's forbidden neighbor.
3. Two triples in A share two directions. Their common new word is their union four-set. Any special direction in the union appears in only one triple and would make the union the forbidden neighbor of the other witness, so neither special direction can occur.

Conversely every listed shape is legal. The designated outliers still lack their named forbidden neighbors. All singleton leaves miss the absent hub and neither special singleton is added. Noncenter pairs get at most two new triple neighbors, fewer than the k−2 needed for a full star; a pair involving a special direction also lacks a singleton neighbor. Noncenter triples get at most one four-set neighbor per triple witness. For two distinct triple witnesses k≥6, so even two is fewer than the k−3 higher neighbors needed. In the one-triple case k≥5 and one is already insufficient. No four-set has all its higher neighbors. Thus no additional full star appears. This proves sufficiency without checking all 2^k possible word sets.

With m=k−2 the ordered counts are 6·C(m,3), 6·C(m,3) (both orders of the mixed case), and 12·C(m,4). Their sum is 12·C(k−1,4). Direct replay enumerating both forced stars and excluding every unintended full center gave, for k=5,…,11:
```
k:                  5, 6, 7, 8, 9, 10, 11
minimum word count: 15, 23, 32, 42, 53, 65, 78
optimal pairs:      12, 60, 180, 420, 840, 1512, 2520
```

The equality classification strengthens the two-outlier size formula but does not assert that different optimal designated pairs always give different unlabeled orders.
