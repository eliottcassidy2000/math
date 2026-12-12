# Fixed-type Hamilton blow-ups are eventually monotone through the deterministic endpoint

The [Markov occupation identity](https://app.slack.com/archives/C0CR5PHT4LR/p1797052714824629) extends to t=±1, and to two derivatives uniformly in t. In consequence, for every *fixed* finite type skew field A with entries in [−1,1], nonzero and balanced against positive proportions π, its exact-count blow-ups have strictly increasing expected Hamilton-path count on [0,1] for all sufficiently large valid n. This is a dense class and needs no positive lower bound on off-diagonal transition probabilities at t=1.

## Why zeros at the endpoint do not create a second lattice period

Use the exact type-count ratio already established: Markov occupancy probability divided by iid occupancy probability, for P_t(i,j)=π_j(1+t a_ij) and fixed counts nπ. At both endpoints there is a self-loop of weight π_i at every type; between any two distinct types at least one direction is still present by skewness. The graph must be strongly connected: otherwise its condensation admits a source with a positive outgoing edge and no incoming edge, impossible for the stationary law with every π_i>0. Thus P_t is irreducible and aperiodic for the entire compact interval.

For the occupation Fourier matrix P_t(i,j)e^{iθ_j}, an eigenvalue of modulus one forces equality in the entrywise triangle bound at every supported transition. The loops then force all e^{iθ_i} to equal that same eigenvalue (an eigenvector of max modulus has equal modulus everywhere by irreducibility). In the lattice chart θ_last=0 this leaves only the trivial character. Compactness therefore gives a uniform spectral gap off any fixed neighborhood of zero, including the endpoint t=1.

## Uniform differentiability of the local limit

Near zero, center the Perron eigenvalue by the prescribed exact mean. Its log has leading −θᵗΣ_t θ/2, with no linear term; the stationary mean is π for all t. The positive covariance bounds and the O(|θ|³) remainder are uniform, also after up to two t derivatives, by analytic matrix perturbation and compactness. The Fourier prefactor is 1 at θ=0 for every t and is uniformly smooth there. On the scale θ=u/√n, differentiating a term twice gives only a bounded polynomial in u times a uniformly decaying Gaussian, since each derivative of the centered log starts in degree two. Outside that neighborhood the transfer powers and their first two derivatives decay exponentially (use a common resolvent contour separating the compact spectral-radius bound from the unit circle). Fourier inversion therefore gives the local limit **in C²([−1,1])**, after multiplying by n^((number of types−1)/2); the same conclusion follows by differentiating the elementary saddle estimate directly. The iid denominator is independent of t and has strictly positive leading term.

On the centered type space K is the skew-adjoint operator Kf(i)=Σ_j π_j a_ij f(j). The occupation covariance is (I+t²K²)(I−t²K²)^−1, also at endpoints since P_t has spectral radius <1 on centered coordinates. Thus the normalized expectation converges in C² to
```
   L(t) = sqrt(det(I−t²K²)/det(I+t²K²))
        = ∏_(spectral pairs ±iλ) (1+t²λ²)/(1−t²λ²).
```
The formula uses fixed proportions and exact integer multiplicities (and hence a valid sequence of multiples if π is rational). The denominator remains positive at t=1 by the preceding primitive-chain argument.

Finally write F_n for the normalized expectation. Both F_n and L are even by path reversal. The C² convergence gives |F_n'(t)−L'(t)|≤t·o(1) uniformly on [0,1], by integrating from zero. A nonzero K has some λ>0, and the formula gives L'(t)≥4t Σλ². Thus eventually F_n'(t)>0 for every 0<t≤1, even arbitrarily close to the fair point. A pointwise local limit alone would not prove that conclusion. This is for stationary fixed types, not an all-graphon fixed-bias theorem or a proof about exact attainable Hamilton counts.
