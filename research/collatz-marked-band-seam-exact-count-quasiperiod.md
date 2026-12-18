# The marked Collatz seam has an exact population quasiperiod

Extends the [minimum-gap seam and conductor](https://github.com/eliottcassidy2000/abstract-structures/blob/e28ec8f959cba671bc3063e8cf57b7cc76165c75/abstract-concepts/collatz-marked-band-minima-and-seam-compatibility.md). Retain the actual marked congruence class and height interval, not the separate minimum on either side.

## General fixed-word compiler

Fix a halving word of length r, a band sequence b_i≥0, and an initial positive gap g. Write its affine path as x_i=(3^i x+C_i)/2^A_i. Odd starts following the word form one congruence class modulo 2^{A_r+1}: the terminal must be odd, and the preceding oddness follows by working backward. The upper start x+g is in the same class iff g is divisible by 2^{A_r+1}. Removing seeds divisible by 3 at either end leaves one or two classes modulo P=3·2^{A_r+1}, according as 3 does not or does divide g. The bands for both paths impose the exact interval
[
 \max_i \frac{2^{A_i+b_i}m-C_i}{3^i}
 \le x <
 \min_i \frac{2^{A_i+b_i+1}m-C_i}{3^i}-g .
]
Thus one chart is an interval in a named seed coordinate plus a finite set of residues in that coordinate. On composing charts, pull a seam interval back by the known affine map and intersect. Pull a seam congruence back by multiplying by 2^{A_i} and imposing the corresponding linear congruence on 3^i x+C_i. Incompatible classes or intervals are discarded. This gives the exact marked population after gluing; one never reselects a local minimizer.

For each residue c, count its integers in [L,U) as max(0,ceil((U−c)/P)−ceil((L−c)/P)). There are finitely many rational breakpoints for the affine envelopes; beyond the last breakpoint each endpoint is one affine function. If the width grows, the count has a constant increment along any shift Q such that Q times each active slope divided by P is integral. If width decreases, the count is eventually zero. If width is constant, it is periodic along that shift. One uniform choice is Q=P·3^r; the actual active slopes often give a smaller Q. This is a count on pairs in the named bands, not a test of adjacency within a cycle.

## Exact example: the 0,1,1,0 seam

For the minimum-width word (1,2,2) the archive reduces feasibility to x=43 mod 192 and (16m−5)/9≤x≤2m−65. Write x=43+192n. The allowed m for each n are exactly
[
 [54+96n,\;24+108n]\cap\mathbb Z.
]
The interval is nonempty precisely when n≥3. The first is 342–348. The n-th and next interval touch or overlap exactly when 54+96(n+1)≤25+108n, i.e. n≥11. Thus the last missing base is 1109 and the entire range from 1110 onward is covered, without scanning candidate bases.

The number of permitted pairs grows by exactly one on the shift m→m+864 for all m≥1110: the upper index grows by nine and the lower by eight. This is the *least* eventual quasiperiod, because the population is m/864+O(1) and an integer count with a constant increment on any eventual progression needs an integral increment. Existence eventually forgets the phase entirely. The count still remembers it.
