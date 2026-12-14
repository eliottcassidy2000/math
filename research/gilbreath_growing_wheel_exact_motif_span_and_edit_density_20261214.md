# Exact length price and near-total editing on growing prime wheels

Start with the half-gap motif (6,6,3) and edit only its last gap, as in the [fixed-wheel seam graph](https://github.com/eliottcassidy2000/math/commit/5cc14bc722cff30b5370abb4b09c12f0d94022ce). Here the wheel contains all odd primes through y≥7, edits must be positive multiples of 3 so each tape stays in one start phase modulo 3, and the new objective is minimum average total half-gap per motif (not minimum edit fraction without any length limit).

Let Q be the wheel product, b∈{1,2} the fixed phase mod 3, and A={0,6,12} the offsets of the fixed part of the motif. For a finite offset set F of multiples of 3 put

    D(F) = (1/3) product_(5≤p≤y) (1−|F mod p|/p),

over primes p. This is the density of legal translations in phase b (independent of which b), by CRT.

## The exact length price

The legal head set is H={x mod Q: x=b mod 3, gcd(x+a,Q)=1 for a∈A}. Adjacent selected heads must be at least 15 apart: two 6s use 12 half-gap units, and the last gap is a positive multiple of 3. Conversely any ordered selection with this spacing gives a legal repaired tape. Join legal heads at cyclic distances less than 15. The only possible positive such distances are 6 and 9: heads mod 5 are {1,2}, so distances 3 and 12 are impossible. Distance 6 moves 1→2 mod 5 and 9 moves 2→1. Thus every head has at most one outgoing and one incoming short edge and a chain must alternate 6 and 9. There are no extra edges across two successive steps, whose total is 15.

The 6-first chain has at most six heads, and the 9-first chain at most five. To check this modulo 7, allowed heads are 3,4,5,6; +6 is −1, +9 is +2. A seven-head 6-first chain needs x and x+3 both allowed (the even-numbered head transitions accumulate +1 per pair), hence x=3, but its first move is impossible. A six-head 9-first chain needs the heads x,x+1,x+2 and the intermediate heads x+2,x+3,x+4 all allowed. These five consecutive residues cannot all lie in the four allowed classes. These checks also exclude wraparound cycles. Thus the conflict graph is a union of paths on at most six vertices.

For j≥2 and d=6 or 9 let F_(j,d) be the union of A translated along the j-head chain with first step d and alternating steps. Then the exact density of the most tightly packed motif starts is

    M_y = D(A) + sum_(j=2)^6 (−1)^(j+1) [D(F_(j,6))+D(F_(j,9))].

A blocked chain contributes zero. This follows from the identity ceil(k/2)=k−(k−1)+(k−2)−... for a k-vertex path: each j-subpath is precisely one start with residues allowed on F_(j,d). Select a maximum independent set in each path and repeat the Q-periodic selection. It attains total half-gap distance Q per |H_selected| motifs, or mean 1/M_y. No aperiodic tape does better, since cutting it into wheel periods loses at most a bounded number of boundary heads and independent-set density gives the same long-run bound.

## Almost every seam must be edited at this minimum

Write D_3=D({0,6,12}), D_4=D({0,6,12,18}), and U=D({0,6,12,15,21,27}). The finite union formula gives

    M_y = D_3 − D_4 + O((log y)^−6),
    1/M_y = 1/D_3 + D_4/D_3² + O(log y).

Indeed other 2-head chains have six distinct offsets and all longer chains have at least seven. Each fixed admissible F gives c_F/(log y)^|F| asymptotically, by the Mertens product and the convergent correction after dividing each factor by (1−1/p)^|F|. All three named sets are admissible for the odd primes, checked directly for p≤7; larger primes exceed their cardinalities. Thus the two displayed exact-product span terms have sizes (log y)^3 and (log y)^2.

An untouched seam joins two heads 15 apart, so there can be at most UQ such seams per period. Conversely, apart from O(Q/(log y)^7) of these pairs, both endpoints are isolated in the short-edge conflict graph. Indeed each potential nearby third head adds at least one offset: the six-site tape of the original pair consists of two different residue classes mod 6, with exactly one 6-spaced triple in each. A new 6-spaced triple must add a site. There are only constantly many nearby head positions; each one has CRT density O((log y)^−7) or zero. Isolated endpoints belong to every maximum independent set. They are consecutive among selected heads, because a point strictly between them would have a short conflict with at least one. Therefore every period-Q packed minimizer has unedited seam fraction

    (U + O((log y)^−7)) / M_y = Θ((log y)^−3).

All repairs stay divisible by 3, but this calculation imposes no further requirement on the nonlinear difference triangle. It prices optimally short tapes satisfying the growing necessary local-prime tests. It does not show that these tapes are consecutive primes, that they preserve a left-edge hot pulse, or that Gilbreath holds.
