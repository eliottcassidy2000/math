# Parallel cyclic Gilbreath has a different rare-hot clock from the moving sweep

Let the parallel cyclic update be T(x)_j=|x_j−x_(j−1)| on n sites, initially independent with P(1)=p and P(0)=P(2)=q/2 where q=1−p, 0<p<1. This is a synthetic cap-two ring, not the anchored prime array. Start from the [exact parallel-ring parity fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/4cf9a35a5a02e3663a03e9e1c551ea0515c3778a/abstract-concepts/gilbreath-cyclic-cap-two-marked-parity-fibers.md). Compare the [anchored moving sweep](https://github.com/eliottcassidy2000/math/blob/a941bed6e2b1a03c628bd205e8c64bbc892df219/research/littlewood-gilbreath-hot-cluster-geometric-lifetimes.md), in which the update used the newly updated predecessor instead.

Suppose t grows so that n q^t→s in (0,∞) along a subsequence. At time t the initially even runs that still contain at least one 2 have Poisson-distributed centers in the normalized circle, with intensity s p q/(2−q). Their remaining lifetimes are asymptotically independent and geometric: probability of still being hot after k additional parallel iterations is q^k. Consequently the probability the whole ring is binary by t+k converges to exp(−s p q^(k+1)/(2−q)), for every fixed k≥0. The limiting laws can also be read as a subsequential lattice-window law for the last height-two time; they do not assert a continuous-time limit.

## One run

An initial odd site acts as a cut. On an initial even run [l,r] of length t+J with J≥1, the marked eligible output segment at time t is [l+t,r]. The parity-fiber lemma gives a uniform word of J height-two bits there, independently in distinct initial runs conditional on the entrance parities. At time t+k the eligible segment is [l+t+k,r] and its hot word is the k-fold adjacent XOR of the original eligible word, now of length J−k. For each step the linear map from length m to m−1 is onto (choose the first input freely and recover the rest by adjacent differences). Hence for J>k the probability of being hot is 1−2^(−(J−k)); if J≤k it is zero. Vanishing is absorbing on each named run. Exact enumeration of all initial words for J≤14 checked 105 pairs (J,k).

Conditional on an onset of at least t+1 even sites, J has law p q^(J−1), neglecting wraparound in the exponentially unlikely no-cut case. The chance of a live output k steps later on that onset is therefore

    sum_(J>k) p q^(J−1) (1−2^(−(J−k))) = q^k/(2−q).

Dividing by the time-t live probability gives q^k. Thus individual lifetimes need not be independent of the visible within-run word, but their marginal law conditional on being hot is geometric.

## Separation of runs and consequence

Each onset has probability p q^(t+1), so the mean number approaches s p q. Partition the ring into blocks of length floor(sqrt(n)) and discard O(log n) guard sites per block. With probability tending to one no onset is discarded, and no candidate run extends beyond t+C log n (a union bound of order n q^(t+C log n) suffices). Use a guard wider than this look-ahead. The resulting marked block events depend on disjoint iid seed coordinates. Two candidate onsets within t+1 sites are incompatible because the second preceding odd would lie inside the first even prefix; otherwise the two defining words are disjoint. Thus the sum over blocks of the two-onset probabilities is O(n sqrt(n) q^(2t+2))=o(1). The independent rare-block limit, with the within-block lifetime as mark, gives the stated Poisson process and independent lifetimes. Conditioning on time-t hot centers is precisely the thinning computed above. The probability q^n of an all-even input contributes nothing to the limit.

For uniform ternary entrances p=1/3, q=2/3 this gives intensity s/6, just as in the moving-sweep calculation in its *own* critical units. But a parallel ring gets to that window at n(2/3)^t of order 1, and surviving clusters thin by 2/3 per iteration; the moving sweep has n2^(−t) of order 1 and thins by 1/2. The equal intensity coefficient does not identify the dynamics. This is why a quiet boundary prefix or a shared linear parity register does not specify the ambient integer clock.
