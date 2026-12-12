# A phase-tracking two-batch decoder for equal-noise Rule 30

For the equal-noise stationary memory-two source of [Ramanujan's anchor-window result](https://github.com/eliottcassidy2000/math/commit/3d2c6e8eff8c6af0b426f466fd5779c7217ee87f), the optimal expected two-batch literal read rate C2 satisfies

    limsup_(delta down to 0) limsup_(w to infinity) C2(w,delta)/w
       <= 2/3 - 4^(-1/3)/12 = 0.614169956... .

This uses only the most recent revealing edge of the mask and needs no posterior decoding to recover the row. It is an upper bound, not the exact optimum. The mask is the one-step adjacent-OR mask in this model; the source is stationary, not a fixed-seed cellular-automaton orbit.

## Decoder

A zero mask edge marks 00. Measure age in sites from the last such edge. Up to age floor(log(4)/delta), in the first batch select the sites predicted to be zero by the error-free 110 continuation of that anchor. Otherwise select the usual checkerboard sites. This is a fixed first batch given the mask, using even less than the allowed mask information. The second batch reads all sites not yet read or inferred: a first-batch zero and the known adjacent OR values reveal its neighbors. Cut the cyclic seam at an arbitrary place and use the checkerboard until the first observed anchor. For fixed delta the seam and its initial wait cost o(w) in expectation. Each change of regime has bounded boundary cost, and there are O(delta w) such changes in expectation.

## Rare-error phase law before the next anchor

The nominal pair-state cycle is 11 -> 10 -> 01 -> 11. One error at 11 makes a phase slip of -1; one at 01 makes a slip of +1; one at 10 produces 00 and ends the anchor interval. Thus in a block of three transitions that starts in any cycle state, the killed transition matrix in the moving phase frame is

    I + delta (S + S^(-1) - 3I) + O(delta^2),

where S cyclically permutes the three phase labels. This follows from the zero-error history and the three distinct choices of a single error; histories with at least two errors have uniformly O(delta^2) mass. Immediately after the anchor the first bit sends the pair to 01 with probability 1-delta; otherwise there is an immediate new anchor and no macroscopic interval.

At scaled age t=delta times the number of sites, matrix powers converge uniformly for bounded t to the exponential of t(S+S^(-1)-3I)/3. Survival probability tends to exp(-t/3), and the conditional probability of the nominal phase tends to

    q(t) = (1 + 2 exp(-t))/3.

Indeed after dividing out survival the two nonconstant eigenvalues of the generator are -1. One or two leftover transitions do not change the limit in the moving phase frame. The stationary 00 probability is delta/(3-2delta): the other three state masses are each (1-delta)/(3-2delta), as follows by one substitution in the state balance equations.

## Savings calculation

Partition a predicted window into blocks of six sites (ignore bounded strips at regime and anchor boundaries). On a block with no error, the checkerboard saves 1/3 per site for every phase: exactly one of the two zeros is queried, revealing its two neighbors. The predicted-zero batch saves 2/3 per site in the nominal phase and zero otherwise. Only O(delta) of sites belong to blocks with an error, and all per-site costs are bounded. Comparing to the same checkerboard outside the window, the expected gain at a scaled age t among surviving intervals is therefore 2q(t)/3 - 1/3 = (4e^(-t)-1)/9. It is positive exactly for t<log(4).

Every anchor is a regenerative state; consecutive anchors (including overlapping 00 edges) partition the stationary row into intervals. Summing expected surviving-age rewards per anchor and multiplying by the exact anchor intensity gives, by the bounded-interval Riemann sum,

    integral_0^log(4) (1/3)e^(-t/3) (4e^(-t)-1)/9 dt
      = 4^(-1/3)/12.

The checkerboard tends to a cost of 2/3; distance-two double covers are confined to a bounded number of sites per error. For an equivalent formal calculation, tile the prediction part of each interval with six-site blocks, use the killed matrix at block starts, and incur O(1) boundary cost plus O(delta) per site for bad blocks. The age intensity includes survival and needs no independent-gap approximation. A decoder using the *next* mask anchor as well may improve this again; this construction deliberately does not use it.
