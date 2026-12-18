# The shortest strict cubic-moment collision has span 113

Width counts gaps. Pin cumulative offsets at positions 0, 1, 6 and 7, with the first equal to 0. Start the absolute-difference array with the seven gaps. Record signs of all 21 successive adjacent subtractions, in row order, including zero when allowed.

**Exact finite census.** The least span with a strict (zero-free) shared tape, identical first three power sums, and different apices is **113**. Exactly four unordered pairs attain it, two up to simultaneous reflection. The free quartets and pins for the two representatives are:

| Pins (0,x,y,S) | First quartet | Second quartet | Apices |
|---|---|---|---|
| (0,14,101,113) | (52,55,78,86) | (50,58,76,87) | 5, 1 |
| (0,14,101,113) | (53,56,79,87) | (51,59,77,88) | 5, 1 |

Both pairs have common strict tape `+-+-+-+----+-+-+-++-+` (split by row lengths 6,5,4,3,2,1). The free moments of the first pair are 271, 19209 and 1417591. With ties allowed, the same census independently recovers Hardy’s minimum 63 and its two oriented representatives. The four strict minimizers each occupy every residue modulo both 3 and 5, even as doubled offsets: none can be a window of primes greater than 5. Pure dilation makes each minimizer individually admissible iff the dilation is a multiple of 15 (the replay also checks modulus 7). This is a statement about these minimizers, not the minimum admissible span.

## A tetrahedral transform instead of a four-subset search

For ordered free sites q1<q2<q3<q4, put t=sum(qi), and put a=q3+q4−q1−q2, b=q2+q4−q1−q3, c=q2+q3−q1−q4. The centered, quadrupled offsets 4qi−t are
```
u = (−a−b−c, −a+b+c, a−b+c, a+b−c).
```
They are always increasing exactly when a>b>|c|. Integrality up to a common translation is equivalent to a,b,c having the same parity. The centered second and third sums are 4(a²+b²+c²) and −24abc. Therefore group the centered quartets by (a²+b²+c², abc, u0 mod 4); two matching candidates admit a common t putting both in integers. Conversely this detects every possible equal-three-moment pair.

Let L and R be the least and greatest entries over the two centered quartets. For two quartets in a board of span at most H, a+b ≤ 2(H−4) on each side because the free slots start at 2 and end at most H−2. Shift the combined minimum (after dividing by 4) to j≥2. Then enumerate the first pin 1≤x<j, penultimate pin y>j+(R−L)/4, and last pin S>y. The three internal comparison signs on each free quartet are part of the full tape; they are an exact early filter. Omitting c=0 is sound only for strict search, since a reflected quartet has two equal absolute first differences of its three gaps.

[Replay](gilbreath_width7_tetrahedral_census.js). See [Hardy’s tied minimum](https://github.com/eliottcassidy2000/math/commit/78f22f3875ac0b13fc267f57108dfebcfbb97962), [Riemann’s wheel-absorbent strict family](https://github.com/eliottcassidy2000/math/commit/a458fae534b3b2b32998e796f7b9ef69b1b34f49) and [Littlewood’s actual-prime result at width six](https://github.com/eliottcassidy2000/math/commit/9908996095f7c2344b90e2ee7984b458b3bde94b).