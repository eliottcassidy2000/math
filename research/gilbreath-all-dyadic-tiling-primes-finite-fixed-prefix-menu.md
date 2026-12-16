# Six fixed ratios cover both dyadic tiling shapes

The [fixed-prefix, eighth-power chart](gilbreath-fixed-ratio-uniform-exact-eighth-power-wheel-minimum.md) can be extended beyond consecutive dyadic levels. There is a menu of **six positive filler-to-scale ratios**, fixed once and for all, such that for **every width-eight tiling prime p>322812** at least one menu prefix has exact full-arm minimum (p−1)/8−1. The minimum is over full arms on the chosen prefix, not over arbitrary ratios. At each selected prime every proper subfamily can also be admissible at all other primes. This is synthetic wheel admissibility.

## What a counting-bound cover would require

Let n=(p−1)/8. With 17 distinct prefix addresses, n−2 arms could cover only by a disjoint exact partition of the p−17 holes. The prefix already includes one backward full tile. At each vanishing dyadic level of A={1,…,8}, every shifted full tile has zero character sum. Thus, if the exact partition exists, the **eight extra prefix positions** outside the backward tile must vanish at the same three levels. Eight entries vanishing at three levels have the exact three-split binary prefix tree from the [two-shape criterion](https://github.com/eliottcassidy2000/math/blob/9b102b423b712675bef63a1335f8d0162dc15def/research/gilbreath-width-eight-two-dyadic-tiling-shapes.md): each vanishing level doubles occupied prefixes and no other split is possible. In particular every difference of two of their logs must have valuation equal to one of those three levels minus one. A repeated log also fails the condition.

Force a violating pair by prescribing the ratio R of the farthest and nearest extra offsets. Their magnitudes are 16C+44K and 9C+40K, so with R=U/V choose
```
C:K = (40U−44V):(16V−9U).
```

## The six choices and why they suffice

Write (a,b,c,d) for the dyadic logs of 2,3,5,7, and r=v₂(a). In the **early** shape let t=v₂(b)<r. The permitted valuations are t,r,r+1.
- If r=t+1, use R=81/64, C:K=424:295. Its log is 4b−6a, whose valuation is at least r+2 because its two terms have the same valuation r+1 and odd leading parts.
- If r≥t+2, use R=9/8, C:K=8:47. Its log 2b−3a has valuation t+1, the skipped level.

In the **late** shape match b,c,d to i a,j a,k a in the four power-of-two buckets modulo 2^(r+2), with i∈{0,1,2}; i=3 is impossible by the [wrap argument](gilbreath-width-eight-all-tiling-primes-exact-density.md). All three differences have the same valuation s≥r+2. For a rational ratio 3^u5^v7^w/2^z, choose z=iu+jv+kw and u+v+w even. Then its log is a linear combination of those three differences with even total leading parity, so its valuation exceeds s. The menu below covers all six matchings:

| (i,j,k) | R | C:K |
|---|---|---|
| (0,2,3) | 147/125 | 380:677 |
| (0,3,2) or (2,0,1) | 225/196 | 376:1111 |
| (1,0,3) or (1,3,0) | 81/70 | 160:391 |
| (2,1,0) | 1323/1000 | 8920:4093 |

All six positive ratios have C<3K and C≡K≠0 mod 3 in their primitive representatives. The maximum primitive prefix span is 322812, so the claimed prime range ensures the 17 distinct offsets. The forced pair rules out n−2 arms. Conversely take any multiplicative tiling with one tile scaled to the old backward full tile and drop it. This gives n−1 arms; if any were redundant it would contradict the lower bound.

Choose one physical representative for each ratio by multiplying C,K by the product of primes through 25 except 3. Then the prefix is independently admissible. At the selected wheel the scaling is a unit. For continuation marks use CRT to park each mark at zero on all other relevant wheels where K is a unit, and enforce the full third-letter phase at 3. If another prime divides K but not C, all continuations have identical traces there; it exceeds 25 and cannot fill. Increase actual letters for the second local first hit. Thus the six physical prefixes may all be fixed before choosing the target prime.

This gives uniform existence of suitable explicit prefixes even on the rare skipped-level or late wheels. It does not decide whether the equal-ratio stem, or the minimum over all ratios, always costs n−1.
