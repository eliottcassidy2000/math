# Exact Gilbreath three-window rank at all widths

Extend [Littlewood's near-dyadic theorem](https://github.com/eliottcassidy2000/math/blob/2a8cbcbfca6c5625f98f87b341e01b833e176ca6/research/littlewood-gilbreath-near-dyadic-three-window-rank-and-triangle-board.md). Let P be a power of two, 0≤h<P, D=P+h, and 1≤w≤D. Read two width-w input windows at 0 and D, and the width-w parity output of the D-fold difference at 0. Conditional on the two named inputs, the exact residual rank is

    r(D,w) = min(w,D−w,2h,P−h).

At w≥D the source windows cover the entire dependency interval and the residual rank is zero. If the source windows overlap count each known position only once.

## Proof

Write K=P−h and f=(1+z)^D over F2. The unknown input occupies positions w through D−1. Reverse the order of the output rows in the residual matrix: its entries are [z^(1+i+j)]f, with 0≤i<D−w and 0≤j<w. The Hankel form gives r(D,w)=r(D,D−w). Also f=(1+z^P)(1+z)^h, so the only unknowns that can occur lie in the two length-h boundary strips, and r≤2h.

Suppose w≤2h. A linear combination of the w output rows with coefficient polynomial Q of degree <w (in the original output order) annihilates the unknown interval precisely if fQ=A+z^D B with deg A,deg B<w. Multiply by g=(1+z)^K:

    (1+z^(2P))Q = gA+z^D gB.

Since w+K≤D, each side has separate low and high blocks. They give Q=gA and B=z^K A. Conversely every multiple of g of degree <w works because fg=1+z^(2P). The kernel dimension is max(0,w−K), giving rank min(w,K). Here D−w≥K. Hankel symmetry handles the case D−w≤2h as well. Otherwise 2h<w and 2h<D−w imply w<K, so w+h<P and the disjoint-strip triangular minors from the original theorem give rank 2h. The endpoint w=D has no unknowns. The original unweighted score-switch construction can thus use 2(2w+r)+1 vertices when w≤D; this is not a minimum over all encodings.

## Prime replay at depth 127

Here P=64, K=1. For 1≤w<127 the entire output adds only one independent bit: the XOR of the middle gap. On a fair tape, the all-zero three-word probability is 2^(−2w−1), not 2^(−3w). The input words are still indispensable. For the odd primes below 10^7, form b_i=(p_i−1)/2 mod 2. Sieve and keep ordinary prefix sums and prefix XORs. For each start i, require zero ordinary sum in both source words, then compare prefix XOR at i+w and i+127. Exact results:

| width | starts | both input words zero | all three words zero | fair expected joint |
|---:|---:|---:|---:|---:|
| 4 | 664448 | 918 | 464 | 1297.75 |
| 6 | 664446 | 19 | 13 | 81.1091 |
| 8 | 664444 | 0 | 0 | 5.0693 |
| 12 | 664440 | 0 | 0 | 0.0198 |

At width four the residual bit passes 464 of 918 already selected cases; at width eight the restriction is entirely upstream. The fair-tape comparison is not evidence for independence of overlapping starts or even for a lag anomaly; see the [fixed-marginal control](https://github.com/eliottcassidy2000/math/blob/d05b3e61fea16fcb2319696ebeb1f192e82f6d7c/research/littlewood-gilbreath-near-dyadic-three-window-rank-and-triangle-board.md#a-lag-control-that-holds-both-full-word-marginals-fixed). Direct binary elimination also checked every h and positive w<D at P=4,8,16,32,64,128.

The [exact conductor energy board](https://github.com/eliottcassidy2000/abstract-structures/blob/84f7c6ea3e78455032db05886ef80a7fff39b896/research/grh-exact-conductor-energy-unweighted-tournament-slices.md) preserves different arithmetic data. It does not control the order of prime signs or the conditional middle XOR at a named lag. The exact rank helps separate those two effects; it does not prove a uniform bound, a magnitude bound, or Gilbreath.
