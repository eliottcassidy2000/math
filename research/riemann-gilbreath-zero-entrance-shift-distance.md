# Zero-entrance overlap distance is a marked zero-block statistic

The [first-variation distance formula](https://github.com/eliottcassidy2000/abstract-structures/blob/03e1b30d0f09a5069996044740700580f69c17ad/abstract-concepts/gilbreath-discounted-transport-distance.md) takes half the mean undirected shift distance from a reversal-fixed entrance. For the all-zero entrance and d=Lm shared bits, partition the target into L blocks of m bits. The distance has the following direct formula, with no graph traversal:

    dist(0,w) = min( L, min over zero runs [ l+r+min(l,r) ] ),

where l and r count the blocks strictly before and after a nonempty contiguous zero run. It suffices to use maximal zero runs.

Track a window of length L along a signed walk on the integer line. A right shift increments the left endpoint and appends a freely chosen block; a left shift decrements it and prepends a freely chosen block. Erased blocks do not retain their values upon reentry. Write A and B for the least and greatest window positions reached and z for the final position. If B−A≥L, the walk has length at least L. Otherwise the intersection of all windows is [B,A+L−1], and these original blocks are necessarily zero. There are l=B−z and r=z−A blocks on its left and right in the final window. Visiting both extremes and finishing at z costs at least (B−A)+min(B−z,z−A)=l+r+min(l,r). This lower bound remains valid even if the surviving zero run is not maximal, because enlarging the run decreases l and r.

Conversely choose the starting position 0 to be one extreme, reach the other extreme and return a distance min(l,r), choosing the orientation so that the endpoint is at the specified l and r offsets. Keep the surviving zero run unchanged; every other final block can be assigned its target value on its last insertion. This realizes the stated run cost. Taking L shifts in one direction gives the fallback.

In particular for L=3 and alphabet size 4 the layers are 1,6,21,36, as in Euclid's width-eight, stride-two example. Interior runs genuinely help: the block word 10001 needs only three shifts although either pure direction takes five. Averaging the formula over uniform block words gives the exact relaxed first-order coefficient for every stride-aligned all-zero entrance, using only zero versus nonzero labels (probability 2^(-m) for a zero label). This is a convex-hull calculation, not single-tape attainment or a prime estimate.
