# Actual signed Collatz mergers in exact square-crop parity gaps

**Proved.** Infinitely many distance-two merger pairs on each signed rail have, at the named checkpoint one shortcut after their starts, a least exact-entry square radius R but a least parity-only radius R+A, with A~sqrt(R). Adaptivity cannot reduce either radius. These are actual Collatz paths, not independently specified table orders.

Combines [Leibniz's distance-two merger](https://github.com/eliottcassidy2000/math/blob/930029d283ec293d4457564a9743fbd18295c2da/research/collatz-distance-two-seeds-exact-endpoint-different-breaks.md) with [Cauchy's multiplication-gap obstruction](https://github.com/eliottcassidy2000/math/blob/1f9f42eaaa71b4df9ca24e5f1e0ff3a9e9f9a23a/research/collatz-parity-only-square-crop-multiplication-gap.md).

Use magnitude n on rail s=+1 or −1, table order 4n+s, and shortcuts n/2 when even, (3n+s)/2 when odd. The two starts x and x−2s have exact odd-hop lists (1,3,3) and (2,4,1) for x≡51 mod 256 on the plus rail, x≡205 mod 256 on the minus rail. Indeed these are the cylinders of the known pairs (51,49) and (205,207): seven shortcut decisions plus the final odd condition use only eight bits. Each pair merges exactly after seven shortcuts, since the two affine numerators are 27x+31s and 27(x−2s)+85s, both over 128.

At the checkpoint one shortcut after each start, one compares orders m and m+12, where m=6x−9 on plus and m=6x−3 on minus. Thus the smaller order runs through m≡297 or 1227 mod 1536 respectively, and every sufficiently large positive m in its class is realized. In each row take any nonnegative k:

| Rail | A | b | d | R | m |
|---|---:|---:|---:|---:|---:|
| Plus | 61+1536k |39|48| A(A−1)−b | R²−d |
| Minus |39+1536k|69|78| A(A−1)−b | R²−d |

The congruence follows at k=0 by direct substitution and persists identically. First pairs of starts: (2185267,2185265) and (332749,332751); respective shared endpoints 460955 and 70189.

Below R, all products are below m. At (R,R), both tables wrap once and the exact entries d and d−12 differ. Up through R+A every product is below 2m and coordinates belong to both tables (the inequalities follow directly from A≥39 and R=A²−A−b). Hence a parity read distinguishes only at a product P in [m,m+11], since m and m+12 are both odd.

At radius R+A−1, if the factor sum is at most 2R−1, AM–GM gives P≤R²−R+1/4<m. If the sum is 2R, the deficit is a perfect square, and neither [37,48] nor [67,78] contains one. If the factor sum is at least 2R+1, the minimum product is attained at sum 2R+1 with one factor at the crop boundary. That product is (R+A−1)(R+2−A)=R²−b+2(A−1)>m+11. At radius R+A, (R+A)(R+1−A)=R²−b=m+9 is inside the separating interval. Below this first distinguishing radius all parity readouts agree, including on adaptive query transcripts.

**Transfer principle.** Whenever an actual packet family supplies orders m,m+g for every sufficiently large m in a fixed congruence class mod L, with g fixed positive and the orders odd, its one-bit square-crop separation has an infinite Ω(sqrt(R)) penalty subfamily. Fix a class for R modulo L. Choose d in the class R²−m mod L such that [d−g+1,d] lies strictly between consecutive squares and d≥g; wide enough square gaps always allow this. Then m=R²−d realizes the pair throughout the arithmetic progression for large R. The same factor-sum split works up to R+floor(sqrt(R)/2), since at sum 2R+1 and crop R+K the extreme product is R²+R−K(K−1)>R² for this K. This transfer requires actual progression support at the observed checkpoint, not merely realizability of the symbolic packet. It proves a measurement lower bound, not descent.
