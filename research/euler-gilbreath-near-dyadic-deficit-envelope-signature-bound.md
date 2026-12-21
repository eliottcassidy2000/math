# A smaller seam signature bank using the actual near-dyadic deficit

In the [grouped signature decoder](./gauss-gilbreath-near-dyadic-seam-grouped-signatures.md), put j=M−c with M a power of two and 1≤c<M, and h=min(c,s). Let Q be the smallest power of two at least c (rather than the smallest at least h). Then the number of priced nonzero signatures is at most
```
min(P+2h−2, Q−c+h),   P=next_power_of_two(h).
```
On the full seam h=c the bound is **Q** rather than the old Q+2c−2. It takes no enumeration and holds with arbitrary nonnegative physical report costs.

Proof: Q divides M. If c<Q, the low Q-block motif of j is the Lucas-support word of a=Q−c, and every occupied block contains this same motif. If c=Q the same is true with a=0. Its support is inside offsets [0,a]. Even when occupied blocks touch, the distance between the final one in one block and the first one in the next is Q−a=c. A window of length h≤c cannot see both. Thus every nonzero signature is already a zero-padded window on a **single** copy of the motif, requiring at most a+h different starting positions. The earlier h-only bound remains useful when h is tiny and Q−c is large, so take the smaller bound.

This is an upper bound, not an assertion that every candidate window is distinct. In particular all-zero signatures can still be discarded, and among equal signatures only the cheapest independent switch is retained by the existing proof. The integer envelope c matters because it supplies the actual empty space between successive marked blocks.
