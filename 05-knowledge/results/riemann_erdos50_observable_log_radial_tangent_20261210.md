# At a marked totient spike, the observable log-radius vector has independent Pareto coordinates

December 10, 2026. The tagged-prime discussion of Erdős #50 distinguishes the angular law from the scalar totient law (compare the [classical local estimates](https://tenenb.perso.math.cnrs.fr/PPP/EulerLocal.pdf)). For the coordinate-basis marking, the small ball has a still richer observable: the logarithmic position of each coordinate's first surviving jump. All of these coordinates converge jointly, not just the direction of the largest jump.

Fix M. For every reduced residue a mod M, use its own coordinate and select primes independently with probability 1/p. Put

    Y_a = ∑_(p≡a mod M) B_p [−log(1−1/p)],
    m = φ(M),  δ=1/m.

Primes dividing M are omitted. Let x be a finite-address point of this vector law, let L=log(1/h), and write U_a=log(1/|Y_a−x_a|)/L. Conditional on the Euclidean ball ||Y−x||≤h:

* With probability tending to one all coordinates approach from above.
* The vector U converges to independent variables with survival P(U_a≥u)=u^(−δ) for u≥1.
* The direction therefore converges to a uniform coordinate axis. More precisely the sorted log-scales log U have independent spacings of rates 1, 1−1/m, …, 1/m, and the order of the associated residue labels is an independent uniform permutation.

These rates concern the logarithms of the **observable distances**, not hidden prime labels. They give an anisotropic small-ball law in addition to the leading angular picture. No claim about a finite positive derivative of the ordinary totient distribution is made.

## Local mass in one residue class

Write c_a for the positive [Mertens progression constant](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf#page=1) in

    ∏_(p≤T,p≡a mod M)(1−1/p) ∼ c_a (log T)^(−δ).

For a fixed scalar target y, the mass of |Y_a−y|≤r is

    (log(1/r))^(−δ) · (c_a w_a(y)+o(1)),

where w_a(y)=∏_(p in the finite address)(p−1)^(-1) if such an address exists and zero otherwise. The finite address, if it exists, is unique: exponentiating an equality of two finite sums gives an equality of products p/(p−1); after common primes cancel, the largest remaining prime divides just one numerator and cannot be canceled. In the finite-address case the portion below y is little-o of the main term.

Here is a direct projection of the last-singleton argument to one progression. Put l=log(1/r), K=1/(r l²), fix η>0 small and Q large, and partition (Q,K] into multiplicative blocks of ratio 1+η. Write λ_j for the sum of 1/p over a block. The prime number theorem in the fixed progression gives λ_j≪η/log P for a block near P≥Q, once Q is sufficiently large depending on η. The probability that no later block is a singleton is O((log P/log K)^δ): the singleton probability in a block is λ_j+O(λ_j²), the sum of squares is bounded, and the sum of hazards is the Mertens log-ratio. Partial end blocks change the comparison only by a bounded factor.

Condition on all selections outside a given block. If this is the last singleton, at most O(1+rP²) primes in it can place the sum in the target interval, by the spacing of −log(1−1/p) at scale P. Its probability is at most O((1+rP²)/P), multiplied by the no-later-singleton probability after averaging the outside configurations. Summing over blocks and multiplying by l^δ bounds the contribution by O((log Q)^δ/(ηQ))+o(1): the rP sum is O(r K (log K)^δ/η). If there is no singleton but there is a nonempty block, its probability is at most the no-singleton probability times O(∑ λ_j²). After scaling this is O(η (log Q)^(δ−1)). Let Q grow and η shrink.

On the event of no selections in (Q,K], expand the cutoff to B=r^(-1)l². The relative loss is O(log l/l) by Mertens, and the independent tail beyond B has expected size O(1/B)=o(r). For fixed Q and each of its finitely many addresses, only the address exactly equal to y therefore contributes at the scaled order. Its probability to be selected, with everything else up to B absent, is the Mertens product times its finite odds factor. This yields the formula and the one-sided assertion.

## Anisotropic scaling and the order of the marks

Coordinate sets of primes are disjoint, so their sums are independent. For every fixed tuple u_a≥1 the rectangular mass is

    P(∀a, |Y_a−x_a|≤h^(u_a))
       ∼ L^(-1) · ∏_a [c_a w_a(x_a) u_a^(−δ)].

The same main term for the base event follows for a ball by sandwiching it between cubes of radii h/√m and h. Thus the conditional rectangular probabilities converge to the asserted product law, with the joint one-sided statement. The scaled ball coefficient is ∏ c_a w_a(x_a); here ∏c_a=e^(−γ)∏_(p|M)(1−1/p)^(-1) because the nonreduced primes were omitted. If any coordinate has no finite address, the ball mass is o(1/L).

Two different limiting log-scales agree with probability zero. Hence the largest coordinate dominates direction, and sorting the logs of independent Pareto variables is sorting independent exponential variables of rate δ. The memoryless property gives the independent spacings and the uniform labelling.
