# The totient collision has an explicit posterior on common prime addresses

December 10, 2026. The [multi-copy marked collision estimate](https://github.com/eliottcassidy2000/math/commit/cbee20afc207294061f2ca41f247aef5ae643ee3) gives the mass and angle of a small difference ball. It also yields a stronger conditional description. Two independent pieces survive in the limit: a finite consensus address with a tilted prime law, and a Poisson process of late disagreements. This does not address the finite-positive-derivative question in Erdős #50.

Let W_1,…,W_k be copies, k≥2, of the residue-marked sum with fixed nonzero rational marks v_a, weight w_p=−log(1−1/p), and Bernoulli parameter 1/p. Use D=(W_2−W_1,…,W_k−W_1). Fix a finite difference address for z. At each prime write C_p for the vector of copy differences of its binary decisions, and c_p for the specified address (zero off a finite set J). Let A^∩ be the set of primes selected by every copy. Then conditional on ||D−z||≤h:

* The **entire set** A^∩ converges in total variation to a product law. For p∈J the membership is zero. For p∉J it has independent probability
      1/[1+(p−1)^k].
  The limiting set is finite almost surely.
* Each copy is within o(h), in conditional probability, of the finite sum given by this common address plus its own fixed choices on J. A nonzero C_p uniquely specifies the k binary choices there.
* Independently of the common address in the limit, the log-scales of late disagreement primes form a rate-k Poisson process with time parameter log log p−log log(1/h) on the positive half-axis. Each jump independently has a uniform residue label and a uniform one-of-k copy label. In particular log(1/||D−z||)/log(1/h) has limiting tail u^(−k) for u≥1, independently of the consensus address and of the first disagreement direction.

The statement about total variation concerns the discrete address, not the distribution of the real-valued copy itself.

## Replace a small ball by an event on independent coordinates

Write L=log(1/h), B=h^(-1)L². Let E_B be the event C_p=c_p for all p≤B. Its probability has the same main term as the small difference ball by the Mertens product of the previous paper: the probability at a zero slot is

    q_p = (1−1/p)^k + p^(-k),

and each of the finitely many nonzero slots replaces the corresponding q_p by the prescribed local probability. The ball has exactly that asymptotic by the cited theorem. Given E_B, the tail beyond B is independent of the prefix and has expected norm O(1/B)=o(h). Thus E_B misses the ball only with conditional probability o(1). Equality of the two leading masses implies that the symmetric difference of the events is o(L^(-k)). Conditioning the *whole prime tape* on the ball or on E_B therefore gives distributions at total variation distance o(1).

Given E_B, for p≤B off J the p-slot is either all zero or all one. Its conditional all-one probability is p^(-k)/q_p=1/[1+(p−1)^k]. Slots beyond B have ordinary all-one probability p^(-k). Replacing them by the tilted probabilities changes the law by at most the sum of the two tails, which tends to zero. The finite-sum approximation of each copy follows from the same O(1/B) tail moment and the fact that the consensus set uses a subset of its primes.

## Late scales and observable first radius

Past B, the independent active-prime probability is k/p+O_k(1/p²); with probability 1−O_k(1/p) conditional on activity, exactly one copy is selected. At such an activity each of the k choices has probability 1/k. For each log-log interval [s,t]⊂(0,∞), the [Mertens progression theorem](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf#page=1) gives sum of 1/p over the marked primes in that interval tending to (t−s)/φ(M). The maximal activity probability there tends to zero, and the squared probabilities sum to o(1). Independent Bernoulli rare-event convergence on disjoint intervals gives the marked rate-k Poisson process. The restriction p>B starts at time o(1). Independence from the finite consensus follows first for p≤Q fixed by independence of disjoint prime slots, then for the whole limiting address by the summable bound on probabilities of tilted selections past Q.

If P is the first active prime beyond B, its jump has norm comparable to 1/P. Given P, the later tail has expected norm O_k(1/(P log P)), by the prime counting bound and partial summation. Therefore the first jump dominates both the angle and the logarithmic radius, with probability tending to one. The first Poisson waiting time has tail exp(−kt), so the observable logarithmic ratio has tail u^(−k) after exponentiating. Coincident geometric rays merely merge the corresponding labels. The whole description holds at every finite difference address, not just at the origin.
