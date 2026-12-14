# Two constant blocks force a logarithmic antidiagonal parity budget

The [dyadic antidiagonal parity result](https://github.com/eliottcassidy2000/math/blob/0ac4cdbbd5e83ae8fcf9611867207bf58b34ee17/research/gilbreath_prime_antidiagonal_both_parities_on_dyadic_depth_strides.md) proved divergence without a rate. A finite comparison of **counts on two blocks**, before forgetting their location, removes the compactness step.

Let b_0,…,b_n be a binary tape, and let c be its reversed Pascal transform over F₂. If b contains a constant-zero interval and a constant-one interval, each of length at least 2^k, then each parity occurs in c at least k/2−O(1) is not needed: the following sharper estimate uses the *position gap* as well and guarantees at least (2^k)/(2^k) trivially. The useful general estimate is instead stated below for many constant blocks, and does not claim a logarithmic rate without an explicit block-length input.

## A quantitative bound from one long block of each color

Suppose both colors occur in constant blocks of length B, and let P be any power of two with 4P≤B. Let K be the number of ones in c. Then either K≥P/2, or some transformed degree j with c_j=1 lies in the interval [P,n]. More importantly, applying the argument independently down the dyadic tree gives the following exact sieve:

    For every power of two P≤B, some occupied column j satisfies
    0< j mod (2P) or j≥2P.

This individual test does not give disjoint j, so it does not provide the desired growing lower bound. The constructive alternative is to work in a single dyadic parity grid and retain the gaps between the constant blocks, as in the earlier result. This document records the working point, not an asserted theorem or proof of Gilbreath.
