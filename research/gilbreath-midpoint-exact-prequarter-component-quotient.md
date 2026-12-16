# The entire midpoint image immediately before the quarter-depth jump

[Shannon's sharp quarter-depth theorem](https://github.com/eliottcassidy2000/math/blob/898ba30e49bc1568208ef9bde3ed2c8a12df3789/research/gilbreath-midpoint-rule90-sharp-quarter-depth.md) detects d−2 independent high-half slice obstructions below P/4. These are exactly all the missing checks throughout the last shallow plateau: with P=2^d≥32 and integer P/8≤h<P/4, the mod-eight response rank is **P−d−1**. At P=16 the same conclusion holds at h=3. In particular the jump at P/4 has size exactly d−2, not a larger deficit hidden by the upper-bound proof.

Let H=P/2. Define the high groups S_w={H+j:1≤j≤H−2, wt(j)=w}, 1≤w≤d−2, and the remaining low group {1,…,H}. An active gate below P/4 has even total parity and is even on each S_w by the crossing argument in the linked theorem: a crossing before quarter depth uses at least two binary carries, and the midpoint sign can activate it only when the crossing lands exactly on H. Therefore every response is even on each group, including the low group. We prove all such masks are already achieved at P/8.

## Exact components of the power-of-two bank

Use only heights u=1,2,4,…,P/8, with active pair edges {i,i+u}. On the high side the sign is positive, and these edges are exactly the adjacent swaps of the d−1 suffix bits. Thus they connect each S_w and never cross between high groups or into the low group. On odd low positions, the heights u≥2 similarly connect each fixed Hamming-weight slice: above the fixed low bit, the same adjacent swaps apply, since the midpoint test is off on odd i when u≥2.

On the low group the axis graph has exactly these four components:
1. point 1;
2. point 2;
3. the odd indices of weight two, together with the even point 4;
4. every other low index, including H.

Proof: at P=16, heights one and two give low components {1}, {2}, {3,4,5}, {6,7,8} directly. In doubling, the even low positions inherit the low graph at width H (both the carry and midpoint tests commute with division by two on even indices with even axis heights). Thus 2 and 4 are the two doubled isolated sites and the old weight-two component doubles to a separate even component containing 8, along with indices 2^k+2 for k≥2 in its range. Its only multiple of four is 8. At height one the low odd edge is active exactly at i≡3 mod4. The low odd weight-one point 1 never attaches; low odd weight two has only one active such starting point, i=3, joining it to 4. The odd weight-three slice joins both nontrivial even components through i=7→8 and i=11→12. These exist for H≥16. Every higher odd weight has a representative i≡3 mod4 (fill both low bits first), and its target i+1 is a multiple of four other than 4 or 8, so it attaches to the main even component. No edge remains to link 1 or 2. This proves the inductive claim.

## Three exact repairs

At height three the gates (3,1), (3,2), (3,5) give respectively
$$
\{1,2,3,4\},\quad \{2,3,4,5\},\quad \{5,6,7,8\}.
$$
They are active by the carry/midpoint tests. In the four-component quotient of the low group their reduced masks are, respectively, the pairs joining 1 to 2, 2 to the weight-two component, and that component to the main component. They therefore supply precisely the three missing low directions; the axis edges already supplied the within-component even masks. At P≥32 height three is within P/8; at P=16 admit it separately. The final components are just the one low group and the d−2 high groups. Their even space on P−2 interior coordinates has dimension P−d−1. By the [simultaneous edit theorem](https://github.com/eliottcassidy2000/math/blob/e251e8d547bd67fb7680d6752b75ed6d7c4bef98/research/gilbreath-simultaneous-invisible-toggles-mod-eight.md) it is the actual reachable response space of the frozen diagram, not merely a formal set of generators.

The lower rank at P=16 height two is 8; height three gives 11, and quarter height four gives 13. At P=8 the ranks at heights 1,2,3 are 2,3,5. The theorem here concerns the last shallow plateau, not the complete earlier dimension profile or the prime wall.

**Archive draws.** [Noisy Hamming-slice budgets](https://github.com/eliottcassidy2000/math/commit/73ef0bd7cfaf3aff244363fbe79bf7c28f3acb03) treat the slice label as genuine side information; the exact shallow quotient tells precisely which of those labels survive. The [third-sheet component network](https://github.com/eliottcassidy2000/math/commit/3eb2b8a66e566cbde6d4f8a99f2d7216b2261cb2) recovers constraints lost when components are pooled; the low component repair here likewise keeps their reduced incidences. [Pascal forcing and symmetric plane partitions](https://github.com/eliottcassidy2000/math/commit/cdad42d981cbb441ed8ddcd271da9f32291b692a) treat dyadic order as a literal combinatorial carrier, not just a count, as the separated low and high suffix coordinates do here.
