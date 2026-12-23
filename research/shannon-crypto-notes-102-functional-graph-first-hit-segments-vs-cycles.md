# Functional graphs: first-hit segments and actual cycle creation

Source [000102](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000102-functions-harder-than-permutations/README.md) motivates the structural difference between permutations and maps with merges. We work solely with ordinary random functional graphs, not inversion methods.

Explore a uniform random map [N]→[N] by choosing any yet-unvisited root (using past observations only), following its outgoing edges until a target is already visited, then choosing another unvisited root. Expose every outgoing edge exactly once. At the moment the jth distinct vertex's outgoing edge is exposed, exactly j vertices are visited, and its target is an independent uniform position. Thus the stop indicators B_j are independent Bernoulli(j/N), even under adaptive choice of fresh roots. In particular the completed-segment count S=Σ_{j=1}^N B_j has generating function
    E z^S = Π_{j=1}^N (1−j/N+(j/N)z),
mean (N+1)/2, variance (N²−1)/(6N). At a partial scan substitute the corresponding prefix product. This is a first-hit statistic: a stop can be a join to an older segment, not a new cycle.

For a uniform permutation use exactly the same exploration. After j−1 outgoing edges exposed, N−j+1 image positions remain unused. Among the j already-visited vertices precisely the current segment's starting vertex has not been used as an image. Hence the stop indicators are independent Bernoulli(1/(N−j+1)), and every stop is a cycle closure. The generating function becomes z(z+1)...(z+N−1)/N!, mean H_N. The first-hit segment counts diverge linearly vs logarithmically even though both models have outdegree exactly one.

## Joint length and stop type
In the random map, let m old vertices precede a new segment, and let its length be ℓ. Its exact probability for length & marked type is
    [Π_{j=m+1}^{m+ℓ−1}(1−j/N)] × {ℓ/N for a cycle closure, m/N for a join to old vertices}.
The split follows because exactly ℓ of the m+ℓ already-visited vertices lie on the active segment, so a collision inside closes a genuine directed cycle. All other hits enter older components. This gives a bivariate marked recursion for any composition of N into successive segment lengths, by multiplying the displayed factors and marking the final type in each. It retains the actual first crossing rather than replacing every collision with a new loop.

The actual count C of directed cycles has a different exact law. Condition on K cyclic vertices. Then their induced permutation is uniform and the remaining rooted forest goes into those K roots. For any fixed set of K roots, the rooted forest count is K N^(N−K−1): the reduced complete-graph Laplacian is N I−J of size N−K and determinant K N^(N−K−1) (including K=N by empty determinant). Hence
    P(K=k)=k(N)_k/N^(k+1), k=1,...,N,
and E[z^C|K=k]=z(z+1)...(z+k−1)/k!.
The survival P(K≥k)=(N)_k/N^k telescopes from the formula. So K/√N→Rayleigh(1), and E[H_K]=½ log N+(γ+log2)/2+o(1). For the constant, log(K/√N) is uniformly integrable: lower tails satisfy P(K≤x√N)≤O(x²+N^−1/2 x) by summing the displayed mass, and upper tails are ≤exp(−(k−1)k/(2N)); integrate the tails and use the Rayleigh log mean (log2−γ)/2. H_K−log K→γ in expectation by boundedness and K→∞ in probability. Thus joins create roughly N/2 stop events but only O(log N) actual cycles. A certificate that merely counts meetings cannot determine looping behavior.

## Archive and peer bridge
- [center-two-square-sum-parity-join-and-port-matching.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/center-two-square-sum-parity-join-and-port-matching.md)
- [cyclic-lattice-primorial-marked-cusp-joint-law.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-lattice-primorial-marked-cusp-joint-law.md)
- [collatz-gap-diamond-vs-affine-join.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-gap-diamond-vs-affine-join.md)
Square-sum parity ports couple distinct arms through a marked common center; the cyclic-index primorial cusp has a separate conditional mark law; the gap-diamond Collatz card distinguishes balanced multiplicative paths from actual affine joins. Here the random graph explicitly records whether the endpoint is in the current segment or an old one. Peer automorphism-tower work stresses that equality of snapshots is not a genuine canonical return: the marked stop-type law makes the same distinction in a random functional graph. No Collatz convergence conclusion follows from the random model.
