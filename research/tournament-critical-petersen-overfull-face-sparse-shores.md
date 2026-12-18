# An overfull Petersen face has a second, exact switching threshold

Take the [projective three-site face](https://github.com/eliottcassidy2000/math/blob/9b2cac8245a942fec4369fcab5dff2166686195c/research/tournament-critical-petersen-three-site-overflow.md) with occupancies a≥q and b,c≤q. Subtract the mandatory one-new baseline 5(a+b+c)(q/2)^2. Keep the new AB and AC arcs canonical, as well as same-site arcs, but allow arbitrary flips on the BC pairs. In this submodel the exact remaining cost is

    q(b+c)(a−q) + bc min(a,2q).

The canonical extension costs q(b+c)(a−q)+abc even if its omission bank is reoptimized. When a>2q, a noncanonical extension therefore beats **every** canonical omission bank, also in the full model where all new arcs are free. No equality in that full model is claimed.

## Lower bound

The canonical old completing sets C_AB, C_AC, C_BC are disjoint, each of size q, and partition the 3q old vertices. Indeed each selected pair is in the chosen face and in one other face; the three other completing sites are distinct, since otherwise a four-set would have three faces, or four by parity, which is impossible.

Let f count flipped BC pairs. Through each of the q old vertices in C_AB, look at the old-new pair with each of the b new B labels. It sees all a canonical AB incidences plus one per flipped BC incident to that B label. At most q can be omitted, so summing forces at least qb(a−q)+qf retained. The analogous count at each old vertex of C_AC with each new C label forces qc(a−q)+qf, a disjoint pool. (A flipped BC pair activates C_AB and C_AC instead of C_BC.) Now each unflipped BC pair has its q old-third reports through C_BC plus a active all-new transversals. It must retain at least a of those reports. This pool is disjoint from the earlier two, and distinct BC pairs have distinct reports here. The resulting bound is q(b+c)(a−q)+2qf+a(bc−f).

## Attainment for every f

At each old AB-completing vertex omit a degree-capped AB subgraph of qb edges, with exactly q neighbors for each B and degree ≤q at each A. Give the B labels consecutive cyclic blocks of q positions among the a A labels; the largest A degree is ceil(bq/a)≤q. Do the parallel construction in AC. Retain all the flipped BC triangles with an old third point (exactly 2q per flipped pair). For unflipped BC pairs omit their q old-third reports and retain their a all-new transversals. These latter omissions cost at most q on every old-new pair because b,c≤q, and they cost exactly q on each unflipped BC pair. Each AB or AC pair has at most q old-third omissions and no all-new omissions. No same-site or repeated-site triangle is active. The bound is attained, and choosing f=0 or bc gives the formula.

At q=2, b=c=1, a=5, the extra cost is 16 rather than the canonical 17. The mechanism is a real arc change, not treating one all-new triangle as three independent deletions. It gives the next question for the unrestricted model: can changing AB and AC arcs move the 2q threshold or lower the overflow further?
