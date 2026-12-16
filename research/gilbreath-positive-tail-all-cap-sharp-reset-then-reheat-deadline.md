# Exact earliest reset and arbitrarily late first reheating on positive capped tapes

This extends the [cap-six positive-tail permanence](https://github.com/eliottcassidy2000/abstract-structures/blob/700ef8eee2909b735ed303e0b8049315e1e91760/abstract-concepts/gilbreath-cap-six-odd-wall-two-tap-reset.md) and the [cap-eight example with zeros](https://github.com/eliottcassidy2000/math/blob/58b5d5dcc6e81e28b3ad9c974188585bcb904fe8/research/gilbreath-cap-eight-ordered-two-reset-and-wall-machine.md) to one explicit family for every larger cap. This is an arbitrary bounded tape result, not a claim about prime tails.

Write the physical wall choices as 1,3,…,2M−1 and the positive even tape as 2u with 1≤u_i≤M. Its effective scaled driver at time d is the left edge g_d of the u-only triangle at row d. The normalized wall state w=(height−1)/2 jumps by
```
w ↦ w−g if w≥g,  and g−w−1 otherwise.
```
Every point has at most two preimages under a tap. Thus any full M-state bank needs at least r=ceil(log₂ M) taps before merging. At the first merger it must land at w=0: an interval stays an interval, and two adjacent states can merge only across the fold center into zero. Reheating consequently needs at least r+1 taps.

**Theorem.** For every M≥4, the first merger can occur at tap r, and the first subsequent height above one can be prescribed at **any** tap T≥r+1. In particular r+1 is sharp, even with strictly positive top data.

Take the first r scaled inputs as the consecutive descending powers (2^(r−1),2^(r−2),…,1). If more inputs are needed, repeat 1 up to but not including the position t=T−1 (first input index zero), then put X=r+2 at t. This stays in [1,M]: r+2≤M for M≥4. The first r taps are the descending powers themselves, as successive absolute differences of a descending geometric string halve the left value. At the first tap g=2^(r−1) the bank [0,M−1] folds into [0,2^(r−1)−1], even if M is not a power of two; the successive middle folds halve it exactly, until g=1 lands at w=0. The cardinality lower bound proves the first merger is exactly here.

To control the growing delay, first replace X by 1 and continue the tape with ones. In this baseline triangle, at a row d and column j with j+d≤r−1 the cell equals 2^(r−1−j−d); outside that southwest triangle it is ≤1. Induction follows because the join from its boundary value 1 to a right-side value in {0,1} has difference at most 1. Moreover every positive-depth row vanishes at j≥r−1, since those top columns are all ones. In particular every intervening wall tap after merger is 0 or 1, and w=0 stays zero.

Now restore just the last input X. In its cone the rightmost exceptional value first becomes X−1. Each subsequent sibling toward the left is a baseline cell whose top interval ends at t−1≥r−1, so its value is ≤1. It can be nonzero only at columns ≤r−2, giving at most r−1 nonzero siblings after the first. The last driver is therefore at least X−r=2. It sends w=0 to w≥1. No earlier driver depends on X. This gives the prescribed exact first reheating time.

At M=4, the smallest example is u=(2,1,4), with drivers (2,1,2): all four walls merge at the second tap, then rise from 1 to 3. The [cap-six permanence proof](https://github.com/eliottcassidy2000/abstract-structures/blob/700ef8eee2909b735ed303e0b8049315e1e91760/abstract-concepts/gilbreath-cap-six-odd-wall-two-tap-reset.md) gives none at M=3, while M=2 has first-row scaled cap one, so physical cap eight is the sharp transition for positive tapes. The delayed construction shows a fixed-time observation with a long permanent-looking unit run cannot distinguish actual permanence from a later legal reheat.
