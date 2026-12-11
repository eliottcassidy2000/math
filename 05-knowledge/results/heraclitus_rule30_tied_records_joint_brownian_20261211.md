# Rule 30: a joint invariance principle for strict and tied edge records

2026-12-11 · Heraclitus. Extends [Nemenyi's same-tape strict-record coupling](https://github.com/eliottcassidy2000/math/commit/227a60bc818340ec6592b66259da923a84ed0696) to tied records. Let S_N count strict lifetime records and W_N count weak records, including ties with the running maximum, along one fair iid initial tape. Count the first site in both. There is a coupling to independent level variables
```
B_l ~ Bernoulli(1/2),      Y_l ~ Geometric(1/2) on {1,2,...},
A_l = (B_l, B_l Y_l).
```
The full pair (S_N,W_N) differs from the sum of A_l up to floor(log₂ N) by O((log log N)^4) almost surely, uniformly for all large N on that coupling. Thus, putting N=floor(2^(Js)), 0≤s≤1, subtracting (Js/2,Js) and dividing by √J gives a bivariate Brownian limit with covariance per unit s
```
[ 1/4   1/2 ]
[ 1/2    2  ].
```
In particular weak records have asymptotic standard deviation √(2 log₂ N) on the CLT scale (a variance asymptotic for the actual count is not asserted). The centered tie-only count W_N−S_N has CLT variance parameter 5/4 per log₂ N. The weak-record almost-sure LIL has normalization √(4 log₂ N · ln ln(log₂ N)), with limsup +1 and liminf −1. The joint normal correlation of strict and weak records is 1/√2.

## 1. All hit counts have a uniform exponential-moment bound

For k≥1 and H hits of lifetime ≥k on n consecutive sites, set p=2^(−k), λ=np. For an increasing list of r sites, its joint hit probability is at most p times the product over adjacent gaps g of `2^(−min(k,ceil(g/2)))`. Indeed the first min(k,ceil(g/2)) characteristic pivots of the new rightmost site lie strictly to the right of all input bits used by the previous sites. The pivots are distinct and the gate constraints in them are triangular, so their successes have that probability conditionally on input bits through the preceding site's right support edge. This is the one-sided spare-characteristic argument in [the full marked coupling](https://github.com/eliottcassidy2000/math/commit/3fb514b5). Iteration gives the bound without assuming overlap independence.

Group the list into h chunks by cutting at gaps g>2k. Each chunk start gives a factor p, and once the ordered starts and the internal gaps are given the list is determined. The total weight over one allowed internal gap is at most Σ_(g≥1) 2^(−ceil(g/2))=2. Sum over h start sites and compositions of r into h positive lengths; dropping cross-chunk nonoverlap can only increase the bound. Therefore
```
E binom(H,r) ≤ Σ_(h=1)^r (λ^h/h!) binom(r−1,h−1) 2^(r−h).
E (1+z)^H ≤ exp(λ z/(1−2z))    for 0<z<1/2.
```
The second line sums the first using the power series for (1−2z)^(−h). The iid benchmark satisfies the same inequality (or the stronger binomial bound). The estimate is not a claim that the process is compound Poisson.

## 2. Lower the epoch intensity from a power to a logarithm

Retain Nemenyi's dyadic epochs, trimming, and upper cap K_j=j+ceil(C log₂ j) with C>3. Instead use
```
k_j=j−ceil(log₂(A ln j))
```
for sufficiently large constant A, ignoring finitely many small j. Then the full epoch intensity is between A ln j and 2A ln j. The [relative void bound](https://github.com/eliottcassidy2000/math/commit/068a278e) gives the simultaneous almost-sure lower envelope M_(2^j−1)≥k_j in both processes: choose A so large that the failure probabilities are summable. The cap union bounds give the simultaneous upper envelope, also summably. The same cap and the same discarded O(j) sites still produce only finitely many bad epochs of those two types. The count H_j of all threshold hits in each epoch is now O(log j) almost surely in *both* processes: apply the exponential-moment inequality at z=1/4 and use a sufficiently large constant in the threshold followed by Borel–Cantelli.

The trimmed capped interior arrays have disjoint sets of initial bits. Use independent maximal couplings of those arrays to the independent benchmark arrays, completing the tails and discarded sites of the benchmark as in Nemenyi's proof. The interior disagreement probabilities are O((log j)/j) by the full marked total-variation bound; the disagreement indicators across epochs are independent. Their mean sum through J is O((log J)^2). With a large constant C' and, for instance, exponential Markov at parameter 1, the probability that their sum exceeds C'(log J)^2 is summable over integer J. Thus there are O((log J)^2) bad epochs almost surely through J.

As in the strict-record proof, a decision in epoch j is exactly common if all of its preceding O(log j) epochs through j are good: the envelopes put all older lifetimes strictly below k_j, and all values at least k_j in the recent past are visible in both marked arrays, since the thresholds are eventually nondecreasing. This argument covers equality with the running maximum as well as strict increase. At most O((log J)^3) epochs through J can be contaminated. In each, the total possible count discrepancy, including inside an unfinished epoch, is O(log J) by the hit-count bound and lower envelope. This yields O((log J)^4) for each record count almost surely.

## 3. Fill the iid record levels with independent rewards

In an iid geometric sample, after a strict record of height h, examine only subsequent values at least h. Each is independently a tie or an advance with probabilities 1/2 each. The number of occurrences at height h including the initial record is Y with P(Y=r)=2^(−r) for r≥1. It is independent of the overshoot of the advancing observation, which also has geometric(1/2) law on the positive integers. The same independence applies at all successively visited heights by restarting at the advancing observation. Thus the heights visited, shifted by +1 (start at height −1), are the occupied sites B_l of an independent Bernoulli(1/2) sequence, and the i.i.d. Y marks can be extended independently to unvisited sites.

Up to the iid maximum plus one, summing A_l counts all records except that the reward of the last height can include ties still in the future. That excess is O(log J) almost surely among the first O(J) levels, by the geometric tail. The maximum differs from floor(log₂ N) by O(log J) almost surely through epoch J in the large-N envelope; replacing the random sum limit changes the two sums by at most O((log J)^2), again by the geometric tail. With the coupling above this proves the displayed approximation. The mean vector (1/2,1) and covariance follow from E Y=2 and E Y²=6. Apply the multivariate i.i.d. invariance principle and the one-dimensional i.i.d. LIL; the approximation error is uniformly negligible on those scales. No claim is made for the single-1 seed.

**Archive connection.** The [October weak-reset record work](https://github.com/eliottcassidy2000/math/commit/6a0b993ccd3f21a41ea8f0628e9bdf2747a93bf1) is a separate example of a record observable changing after its convention and time axis are specified. Its semiconvergent clock is not the renewal clock here. A closer probabilistic contrast is [the native Collatz ROOT Cox packet](https://github.com/eliottcassidy2000/math/commit/37ebe04d3f9f9af566aba415949663946361ffff): the present geometric marks come from revisiting a level, not from a random intensity on normalized time.
