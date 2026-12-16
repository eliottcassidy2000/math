# Exact erasure and corruption budget for fixed Gilbreath guards

This strengthens the [two-guard inversion](https://github.com/eliottcassidy2000/abstract-structures/blob/5c5d515ac737a2dc03c6cac3eabfd3f8701ded1c/abstract-concepts/gilbreath-pooled-loss-two-guards.md). Work on arbitrary finite nonnegative integer tapes, with no external side information beyond the named guard-difference reports. A fixed guard is a marked prefix cell; its state updates by g_(t+1)=|g_t−x_t| for the original left edge x_t. Its report is the difference between the guarded row mass and the original row mass. Faults below are in the **individual difference reports**, not a common error on the original mass reused across guards.

For arbitrary horizons, if up to e reports at each depth can be erased and up to f others incorrect, the minimum number of guards for exact boundary recovery is
```
2(e+2f+1).
```

## Sufficiency and the exact per-row distance

For two different candidate left cells x,y, their named distance vectors agree exactly on guards whose current position is (x+y)/2. A pair of guards from opposite initial parities stays opposite, since all positions at one fold are translated modulo 2 by the common x_t. Thus with k=e+2f+1 guards of each parity, at most k coordinates can agree, and the distance is at least k. The standard error/erasure criterion k>e+2f recovers x_t uniquely; now update *all* positions from that decoded x_t, including positions whose reports were missing or corrupt. Initial positions can all be distinct, or one can repeat a placement if its reports have independent fault slots.

## Necessity for a fixed bank on physical tapes

Suppose one parity has at most e+2f guards. Fold using the midpoint of the minimum and maximum positions of the other parity as wall value. That midpoint is an integer; the positions of that group remain one parity, and their diameter falls by at least a factor of two. Repeat until all of that group's guards share a position c. If c=0, one extra wall value 1 moves them all to c=1. Compare next wall values c−1 and c+1. The large group's output is identical; the two complete named report vectors differ in at most e+2f positions. Erase up to e differing slots and split the remaining differences between the two putative reports, using at most f errors on each, to make the observations identical. The same prefix observations are exact in both cases.

These adversarial wall histories are realizable, not freely assigned formal states. Having fixed a_0,…,a_(t−1), the left depth-t fold as a function of the final seed z=a_t is a composition of maps u↦|u−c_j| along the right extreme path; each c_j is a fixed nonnegative integer from the already chosen prefix. Solve backward for any desired x_t≥0 by taking the plus branch at each inversion, namely u=c_j+(desired output). Induction realizes any finite nonnegative integer wall history with an actual finite synthetic tape. In particular the collision is at the final reported depth, so even offline decoding from the full supplied record cannot help.

## Cheap residue plus marked guards

If a separate oriented interval read supplies x_t modulo 4, then the midpoint of two candidate x values always has the known parity of x_t. The *opposite* parity group alone distinguishes them, meaning only e+2f+1 guards need be read at that depth from the same bank. Their unused partners can still be updated from the recovered cell. This links high-value guard reads to the [modular overlap checksum](https://github.com/eliottcassidy2000/math/blob/494c234e009c87b6bf8c2b089703b8a5feaf4d21/research/gilbreath-staggered-loss-wall-checksum-interface-runs.md). It does not prove an all-depth prime bound or identify actual consecutive-prime fault witnesses.

## Fractional placement changes the model

The sharp count above is for **unscaled tapes with integer guard placement**. If [the separate fractional-guard construction](https://github.com/eliottcassidy2000/math/blob/a8eb19d233ab7b53a7991ded7e00064c6bd4a4c9/research/gilbreath-single-fractional-guard-mass-decoder.md) is allowed, triple the original tape and choose guards not divisible by three. The midpoint of any two distinct scaled candidates, if integral at all, is divisible by three. Such a guard never enters that residue class. Thus each named report is injective, and exactly e+2f+1 guards are necessary and sufficient in this scaled model: fewer coordinates cannot distinguish two candidates after e erasures and f arbitrary errors. In physical unscaled coordinates those guard positions were fractional.
