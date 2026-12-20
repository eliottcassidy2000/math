# Exact online cap budget from an unfinished reverse path

This extends the [extremal-loss criterion](https://github.com/eliottcassidy2000/math/blob/87ece08522efd909e8b6997cab2d85c3c38f3539/research/euler-gilbreath-sperner-extremal-loss-words.md). One need not know the whole turn word to price the strongest possible endpoint amplification in the reverse loss ledger.

Fix depth n≥2 and an outer side. Let E mean expansion on that side, S a stay, N=n−1. Read a prefix of at most N steps. Keep e=#E, s=#S, A=0 initially, and P=0 initially. For each E first set P=max(P,A+binom(N−s,e)), then increment e. For each S first add binom(N−s−1,e−1) to A, then increment s. Out-of-range binomial coefficients are zero. After reading the prefix, put m=max(e,floor((N−s)/2)). The exact maximum of the one-loss coefficient at that endpoint over **all** completions of the word and choices of loss is
```
max(P, A + binom(N−s,m)).
```
For an endpoint that ultimately is the marked base site, its coefficient is at most 1, which does not increase this completion bound. The formula is a sharp statement about the path-based linear majorant, not about the realizability of every completion by real cones having a prescribed loss pattern.

## Why no hidden suffix can do better

In the [Sperner proof](https://github.com/eliottcassidy2000/math/blob/2ea807ad92387b0bc89624bccbc026c3aae1d915/research/gilbreath-real-cap-sharp-sperner-stability.md), a future loss receives an already fixed choice of families indexed by the s visited S labels. Those are exactly the A contributions. Every new subset in the antichain must avoid all s labels. Every future family's set size is at least e, since the number of expansions never decreases. LYM on the remaining N−s labels bounds the unread contribution by the largest binomial coefficient among ranks at least e, exactly binom(N−s,m).

To realize that ledger value, add m−e expansions and inject the loss on the next E. That step is available because m+s≤N. The avoiding family is the entire rank-m layer of the unused labels. The past E injections have their complete coefficients already determined, independently of the suffix; the past S losses do not inject on this side. The largest past coefficient is therefore P.

The maximum is nonincreasing as more bits are read. E followed by S (or S followed by E) can constrain the residual rank without requiring the rest of the path. This is the [marked first-hit](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536) and [guarded address](https://github.com/eliottcassidy2000/math/commit/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6) viewpoint: a prefix pins a layer on used labels; the unread block is optimized separately, but only after keeping the part of the loss measure already assigned. The additive split is disjoint by named stay labels, not by a guess about independent losses. This does not settle the prime-2 wall.

## Independent finite replay

Enumerate all full E/S words, and in each word give a single loss unit mass. Maintain the current outer-side coefficient list in outer-boundary coordinates. When a step is E, append a zero first. Replace each entry by its suffix sum plus the injection bit, which equals 1 exactly for the marked E loss or for an S step strictly before the marked loss. Maximize the final outermost coefficient over all marked losses and all full words beginning with each prefix. This agrees with the formula on all 4,082 prefixes at depths 2–11.
