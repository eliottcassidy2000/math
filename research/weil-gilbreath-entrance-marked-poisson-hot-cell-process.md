# Hot cells in the entrance window form a marked Poisson process

Extend [Littlewood's dyadic entrance law](https://github.com/eliottcassidy2000/math/blob/9e75b4a5e03bfc287ed3d6b9cf035cc4de78b7ee/research/littlewood-gilbreath-cap-two-uniform-entrance-dyadic-cooling-window.md) and [Riemann's all-time hot probability](https://github.com/eliottcassidy2000/math/blob/ea0957866f58a8ce07c3523a90dec5d6827e8450/research/riemann-gilbreath-cap-two-random-entrance-poisson-clock.md). At cap two and constant-one boundary, let entrances be iid with height 1 of probability p∈(0,1), splitting the other mass equally between 0 and 2. Suppose n2^(−t)→s∈(0,∞). Record the final locations of all 2s divided by n, with multiplicity. They converge to a compound Poisson point process on [0,1]:

* The cluster centers have constant intensity s p(1−p)/(1+p).
* Independently at each center, the number of surviving 2s is geometric on {1,2,...} with success parameter 2p/(1+p).

Uniform ternary entrances give intensity s/6 and geometric(1/2) marks: the limiting total has mean s/3 and variance s. In particular the cells are not a simple Poisson process with intensity s/3; they remain clustered at microscopic scale.

## Mark of one launch

A launch is the first eligible location in a zero run, i.e. its (t+1)-st zero with the prior run delimiter 1. Riemann's stationary shift register has launch probability 2^(−t)p(1−p). Conditional on launch, the number L of eligible locations in the run is geometric(p), since each extension requires one fresh zero innovation. By exact parity fibers the hot bits are independent fair bits conditional on the complete parity path. Let A be the number of hot locations of the run. Conditional on L, A is Bin(L,1/2), so, putting a=(1+z)/2,
```
E z^A = p a/(1−(1−p)a).
P(A=0)=p/(1+p).
E(z^A | A>0) = 2p z/(1+p−(1−p)z).
```
This last generating function is the stated positive geometric mark. The centers can be placed at launches because all contributing locations are within O(log n) of the launch with probability 1−o(1) across the entire interval (truncate with a sufficiently large constant).

## Joint limit, not just a one-point law

Use the mixing blocks in the cited all-time proof, retaining the *whole* mark of any single launch in a kept block. Their burn-in, discarded gaps and long-run truncations contain no surviving hot location with probability 1−o(1). The near/far launch-pair estimate there bounds all double-occupied blocks by o(1), without any assumption on their marks. Gaps couple the retained stationary blocks to independent blocks with total error o(1). In each independent block the single-launch mass for any bounded function of the mark is the block length times the stationary one-launch mass, up to the probability of another launch; the sum of those errors is o(1).

For example, for a continuous nonnegative test function f on [0,1], replace f at every retained hot location by its value at the block center. The block widths vanish after division by n, the expected total truncated retained mark is O(1), and uniform continuity bounds the replacement error in the Laplace functional by o(1). The independent block product tends to
```
exp(−s p(1−p) ∫_0^1 (1−E exp(−A f(x))) dx).
```
Removing zero marks gives the process stated above. This also gives independent limits on disjoint macroscopic subintervals.

[Exact/partial reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) separates the event of a hot block from its full surviving payload. [Shared witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) retains the common parity run underlying all its nonzero marks. [Local/global update](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) gives microscopic geometric decorations and macroscopic independent centers. This is a synthetic random-entrance theorem only.
