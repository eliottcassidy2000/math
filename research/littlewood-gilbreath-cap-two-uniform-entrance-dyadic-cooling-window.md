# The uniform-entrance cap-two cooling window is earlier than the distinct-output window

Fix the cap-two moving sweep with constant boundary 1,
`y_j(s+1)=|y_j(s)−y_(j−1)(s+1)|`, and let the n entrance heights be independent and uniform on {0,1,2}. Let t be dyadic. In the scaling t→∞ with n·2^(−t)→s∈(0,∞),
```
Pr(some output height is 2 after t sweeps) → 1−exp(−s/6).
```
This samples **entrances**, not distinct attainable outputs. The [distinct-output window](./riemann-gilbreath-cap-two-rare-hot-block-window.md) is instead about 2 log₂ n deep. The first fold biases the output law strongly enough that the typical surviving height disappears near log₂ n in the entrance experiment (proved here on the dyadic time subsequence). Neither experiment models actual primes.

## Dyadic lanes and hot marks

Write η_j for entrance parity and P_j for final parity, with addresses from 0. Entrance parities are iid with zero probability q=2/3. For j≥t, reverse t binary sweeps. Lucas's identity at dyadic t gives
```
η_j = P_j XOR P_(j−t).
```
The first t final bits are functions only of the first t entrances. Each remaining bit is its lane predecessor toggled by a fresh independent η_j. Thus after initialization the t interleaved lanes evolve independently conditional on the first t bits, with retention probability q and unique fair stationary distribution. Boundary ones prevent any address j<t from carrying height 2.

By the [exact cap-two fiber rule](https://github.com/eliottcassidy2000/abstract-structures/blob/134e891a66a312a97f73868c4d955458431027a0/abstract-concepts/gilbreath-cap-two-sparse-clock-all-iterate-fibers.md), j≥t is eligible iff P_(j−t),…,P_j are all zero. Conditional on the parities, its hot marks are iid fair across eligible addresses. Indeed the entrance hot bits are iid fair at the even positions and the eligible output map is a surjective binary linear map, giving uniform independent marks. One may therefore generate fresh, mutually independent fair auxiliary marks at the output positions.

A stationary run starts when a 1 is followed by at least t+1 zeros. The first t bits of that pattern use the lanes once and cost 2^(−t). The next two bits revisit the first and second lanes and cost (1−q)q, respectively. So its rate is 2^(−t)(1−q)q. Given a start, each extra zero revisits a zero and costs q, independently until the first 1. The number J of eligible positions supplied by the run has Pr(J=j)=(1−q)q^(j−1), j≥1. The run is hot with probability
```
1−E 2^(−J) = 1/(2−q).
```
The stationary hot-run rate is therefore 2^(−t)q(1−q)/(2−q)=2^(−t)/6.

## Why the rare run events have the Poisson limit

Here is a block proof that also handles the arbitrary distribution of the first t lane states. Choose a separation length b=O(t log n) with sufficiently large constant. Each lane after l visits is within |2q−1|^l of stationarity, regardless of its initial state. Consequently all t current lane states couple to independent fair states with probability of failure O(n^−4) after b updates. Truncate the extra zero run of each candidate at b; the probability that any truncation matters is at most n q^b. Split the axis into blocks of length floor(√n) separated by gaps of width 3b, allowing the test to look forward through its own block before the next gap. Successively coupling the starts makes the retained block trials independent with total variation error o(1).

The lost sites in gaps, including O(b) initial or final sites, do not contribute in the limit. For interior lost sites use stationarity up to O(n^−4) per position. For the initial O(b) sites a required zero block specifies t+1 independent affine constraints on the independent entrance parity coordinates: the finite inverse sweep is an invertible triangular affine map. After choosing pivot coordinates, the probability of satisfying those constraints is at most q^(t+1), because each pivot bit is determined by earlier choices and each bit has maximum atom q. Thus O(b q^t)=o(1).

Within one retained stationary block of length B, the mean number of hot-run starts is B·2^(−t)/6+o(B/n). Pairs of candidate starts at distance ≤t+1 are impossible, since the second start's required 1 would sit inside the first zero run. For distances between t+2 and 3b, condition on just the first required 1 and t+1 zeros, and ignore its hot marks: the second required zero block uses t+1 fresh innovations, giving conditional probability at most q^(t+1). Their total contribution to the second factorial moment is O(B b 2^(−t)q^t)=o(B/n). For distances above 3b, couple the lanes again after the first truncated test, giving O(B²·(2^(−2t)+n^−4))=o(B/n). Thus a retained block has any hot run with probability B·2^(−t)/6+o(B/n), and two or more are negligible over all blocks. Taking the product of their no-hot probabilities gives exp(−s/6).

The difference from the uniform-distinct-output calculation comes from weighting each output by its exact entrance fiber. The argument does not claim that the same limit constant holds at non-dyadic times, where the lane recurrence changes.
