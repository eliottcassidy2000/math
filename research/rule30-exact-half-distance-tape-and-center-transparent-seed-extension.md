# An actual alternating distance-one tape and a center-transparent seed extension

The [six-time endpoint optimization](https://github.com/eliottcassidy2000/math/blob/b8e2a70db05f1b1e31f4acc2d5be3ab85f8cd9b4/research/rule30-distance-one-tape-sharp-endpoint-bound.md) left open whether an actual Rule 30 pair can spend density 1/2 at distance one. **Yes: the seed {0} and the seed {0,2} have distance one at every even time and distance three at every odd time. More strongly, their stationary center columns agree at every time, starting at t=0.** All the finite seeds {0,2,...,2k} share that same trace, as does the right half-line alternating seed.

## The named four-state moving comparison

Let x be any finite seed whose rightmost live site is a and whose site a−1 is zero. Extend x by a live cell at j=a+2, obtaining x'. In a frame whose origin is j+t at time t, the update reads
    T(u)_r = u_r XOR (u_(r+1) OR u_(r+2)).
This follows by substituting the moving coordinate into f(L,C,R)=L XOR (C OR R). The half-line r≥−4 is closed under this update. Encode its finitely many ones as binary bits with r=−4 given weight 1. At t=0 the two restrictions are (4,20) or (5,21), depending on the old bit a−2. These pairs have exact two-step returns:
    4 → 7 → 4,       20 → 27 → 20;
    5 → 6 → 5,       21 → 26 → 21.
The XOR masks are 16 at even times and 28 at odd times, i.e. the relative discrepancy sets are {0} and {−2,−1,0} respectively. No discrepancy reaches r<−4: from a singleton at r=0 only r∈[−2,0] is causally accessible in one step, and from these three sites only r∈[−4,0] is accessible in the next. Induction with the four-state calculation proves the pattern on the whole line, not just the restricted prefix.

The ordinary coordinates of all discrepancies are therefore j+t at even times and j+t−2,j+t−1,j+t at odd times. In particular they are always strictly right of a. Every column at or left of a is exactly unchanged for all time. After appending j its preceding site j−1 is still zero, so we can append again. Starting at a=0 proves the center-trace equalities for the finite even staircase, and finite speed passes those equalities to its local limit, the initial row one at every nonnegative even site and zero elsewhere.

The same pair {0},{0,2} realizes the exact alternating distance-one tape forever, so 1/2 is the true sharp asymptotic fraction over arbitrary pairs, not merely a relaxation value. The example has unequal right endpoints. If common endpoints are required, for any finite observation horizon append the same distant right endpoint to both seeds, outside the two discrepancy cones and their input domains; finite speed preserves the tape for that horizon. This supplies sharp limiting window density even within equal-width finite pairs, without claiming one equal-width pair realizes the pattern forever.

## What transfers to the prizes

The [Rule 30 prizes](https://rule30prize.org/) for the single-seed stationary center can be formulated identically for the step interface between a zero half-line and a fixed alternating half-line. The construction gives an exact alternate initial geometry, not a proof of aperiodicity or balance. Unlike a random-background argument, every bit of the same stationary trace survives this change. This is a physical version of the [retained cross-fold seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), a [guarded recursive append](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), and a [finite-period band versus moving boundary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md).
