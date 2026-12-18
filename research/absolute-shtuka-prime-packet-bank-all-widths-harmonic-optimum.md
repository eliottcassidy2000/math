# Exact large-prime packet packing for every fixed chart width

[Shannon's common Newton chart bank](https://github.com/eliottcassidy2000/math/blob/5aaa8232aecd80ce177ea2e22eaca7811ce07075/research/absolute-shtuka-common-puncture-bank-prime-packet-packing.md) reduces the all-prime read of one named order k to packing disjoint prime packets. The proposed finite LP has a closed solution in every width: **the total-slot lower bound is attained**.

Fix r≥1 earlier anchors per chart; the chart includes the new mark, so its size is r+1. Write
     
    W_r(k) = Σ_{sqrt(k)<p≤k} min(r,floor(k/p)),     H_r=Σ_{j=1}^r 1/j.

For every fixed r and all sufficiently large k, the bank restricted to primes above sqrt(k) needs exactly ceil(W_r(k)/r) charts. The full stagewise bank B_r(k) satisfies

    ceil(W_r(k)/r) ≤ B_r(k) ≤ ceil(W_r(k)/r)+π(sqrt(k)),
    B_r(k) ~ (H_r/r) k/log k.

In particular, five-site charts have coefficient 25/48, six-site 137/300, and seven-site 49/120. These are stagewise bounds for one named read after the lower orders are settled. They do not assert the corresponding lower bound for an unrestricted bank whose charts mix orders.

## Saturating the capacity

Prime p>sqrt(k) needs a whole packet of size j=min(r,floor(k/p)), whose entries cannot be shared by another prime above sqrt(k). For k>r² the asymptotic supplies, in units U=k/log k, are w_j=1/[j(j+1)] for j<r and w_r=1/r by the prime number theorem. The total slot supply is Σ j w_j=H_r, also by summing the packet tails.

Pack size r separately. Process sizes j=r−1,…,2 downwards. Use q_j=floor(r/j) packets of size j and one packet of size s_j=r mod j as a filler if s_j>0. Set aside the fewer than q_j packets left over at stage j. When all these groups are packed, put each set-aside packet in its own bin and fill with size-1 packets. Finish by packing the remaining ones in bins (at most the last is nonfull).

The only issue is running out of a filler. Fix size s≥1 with s<r. The total possible demand from *all* larger sizes, even if not depleted at all, has asymptotic upper coefficient
     
    Σ_{j>s, r mod j=s} w_j/q_j.

Put R=r−s, m=floor(R/(s+1)). For a term, q=R/j is a positive divisor of R with q≤m, and w_j/q=q/[R(R+q)]. If m=0 there is no demand; otherwise the sum is bounded by m(m+1)/(2R²)≤1/(s+1)², strictly smaller than w_s. Thus for each fixed r, every size keeps a linearly growing surplus over filler demand. In particular the ones can also fill the O_r(1) set-aside packets. The argument proves an *integer* optimum, not just an LP optimum or a rounding loss: every used bin is full except possibly the last. The r=1 case is immediate.

The deterministic test above, counting only large primes, succeeds at k=10,000 for every r=2,…,12; their exact minima are
     
    924, 765, 659, 583, 525, 479, 441, 410, 384, 361, 341.

For example r=12 at k=1,000,000 needs 21,999 charts for the large-prime subproblem. At finite k when the greedy test succeeds, no asymptotic assumption is required. When it fails, no negative conclusion follows.

## What is actually being shared

The [CRT hypergraph cover](https://github.com/eliottcassidy2000/math/commit/472f3685797fcdc3a1b04555f75c4ce1150adea8) shows that arbitrary cross-prime gluing banks need not be tractable. Here high-prime packets are *disjoint* and have a specific descending supply that pays for every remainder. The [arithmetic-progression Newton staircase](https://github.com/eliottcassidy2000/math/commit/b825236772bd528c83cea8c0fa4973aa45316a88) identifies the stagewise chart target; the [tournament wedge ledger](https://github.com/eliottcassidy2000/math/commit/780644c8974db7d48b3ed42433d7382dfd4565c8) distinguishes the named modulus from a scalar total; the [adjacent-edge pairing](https://github.com/eliottcassidy2000/math/commit/472f3685797fcdc3a1b04555f75c4ce1150adea8) is the unit-capacity-relative analogue. Here the harmonic sum counts layers of occupied slots, not possible primes counted twice. This is integral interpolation and asymptotic chart design, not global shtuka descent.
