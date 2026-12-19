# The same critical cooling law holds at, and just before, dyadic time

Take the synthetic cap-two strip with constant-one moving boundary and independent entrance heights. Write p=Pr(height 1), with 0<p<1 fixed, and Pr(height 2 | entrance parity even)=1/2. Write θ=1/2 for the resulting thinning probability. Let T_n be the first binary time. If q→∞ through powers of two, t is either q or q−1, and n 2^(−t)→s∈(0,∞), then
`
Pr(T_n≤t) → exp(−s α),
α = p(1−p) θ/[p+θ−pθ].
`
For uniform entrance heights p=1/3 and θ=1/2, so α=1/6. [The dyadic-time law](https://github.com/eliottcassidy2000/math/blob/9e75b4a5e03bfc287ed3d6b9cf035cc4de78b7ee/research/littlewood-gilbreath-cap-two-uniform-entrance-dyadic-cooling-window.md) already establishes that case at t=q. Just before it, the eligible windows are *constant* runs in the dyadic lane word rather than only zero runs, and the scaling compensates exactly.

## The run and its thinning

With the convention that the unit boundary is the constant coefficient, the parity series multiplies by (1+z)^−1 each step. Write u_j for the time-q parity lane word. The identity (1+z)^q=1+z^q makes its q residue lanes independent binary chains flipping with probability p on each visit, with fair stationary marginals. At t=q the hot-eligible locations are endpoints of length-(q+1) zero windows of u. At t=q−1 the strip parity is the adjacent XOR of u, so eligible locations are endpoints of length-(q+1) *constant* windows of u. Ignore the left-boundary locations where the constant one makes eligibility impossible. These are exactly the zero-window conditions from the [cap-two image law](https://github.com/eliottcassidy2000/abstract-structures/blob/134e891a66a312a97f73868c4d955458431027a0/abstract-concepts/gilbreath-cap-two-sparse-clock-all-iterate-fibers.md).

Rank of the triangular hot-bit map makes the eligible output marks independently fair conditional on parity, because the free even entrance heights encode independent fair bits. The same computation with an arbitrary θ also applies to independent thinning directly on eligible outputs, but not to a biased distribution of entrance hot bits without a further argument.

For stationary lanes, a run start with q+1 zeros has probability 2^(−q)·p(1−p). Indeed its first q bits are fair from distinct lanes, the prior bit differs with probability p by stationarity and reversibility, and the extra bit repeats its lag-q predecessor with probability 1−p. For constant runs the probability doubles. Once such a run starts, the number L of eligible slots in it is geometric on {1,2,…} with terminal probability p: every next step uses an independent fresh flip, whose no-flip outcome prolongs the run. A run has at least one independently marked hot slot with probability θ/(p+θ−pθ), by summing E(1−θ)^L. Thus the intensity per tape site of marked runs is α 2^(−t) in both cases.

## Why the run starts are Poisson on the critical scale

Discard the first O(q²) indices and couple all q lanes to stationarity. The coupling error is O(q|1−2p|^(Cq)) for a burn-in of Cq² steps. The discarded portion produces no hot site with probability tending to one: triangularity in the last t+1 independent entrance bits gives eligibility probability at most max(p,1−p)^(t+1) for each of its polynomially many sites. Choose C large enough that the lane mixing error is o(2^(−q)).

Divide the remaining positions into blocks of length q³ separated by gaps of length Cq². Omit starts in the gaps and in a width-2q fringe at each block end; their expected marked starts tend to zero, by the intensity calculation and the vanishing omitted fraction. Truncate run extensions after q further positions, with error O(n 2^(−q)(1−p)^q)=o(1). After this truncation, all tests for an included start use bits and independent thinning marks within its block. Coupling through the gaps makes the blocks independent up to total error O(n q |1−2p|^(Cq))=o(1).

Two distinct included run starts in one block must be at least q+1 apart. Conditional on the bits through the first start's required q+1 window, each bit of a second such window is a fresh lane transition and its probability of a specified value is at most max(p,1−p). Conditioning further on intervening bits gives the same bound. Hence the probability of two or more start events in a block is O(q^6 2^(−q) max(p,1−p)^q), negligible relative to the q³ 2^(−q) first moment. Marking can only reduce that pair bound. The probability of a block with a marked run is therefore its length times α 2^(−t), up to a relative o(1). The independent rare-block product tends to exp(−sα). Boundary fringes or a run already crossing the initial discard point cost o(1) by the same eligibility estimates. Since binary is absorbing, no marked run means T_n≤t.

This is a critical-window law for an iid synthetic entrance model (or explicit independent thinning of eligible outputs), not a prime-gap estimate and not the distinct-output sampling law.
