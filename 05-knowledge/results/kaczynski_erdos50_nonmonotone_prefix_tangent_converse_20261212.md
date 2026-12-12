# Erdős #50: a nonmonotone prefix tangent determines the full local law

The [open problem](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/50.lean) asks whether the totient-ratio distribution ever has a finite positive derivative. This note proves an exact equivalence with scale-dependent truncations, not that the tangent cannot occur. Earlier [forward polynomial cutoffs](https://github.com/eliottcassidy2000/math/commit/658f559f34a9140d199ad2ad4a994df0489dd101) are deeper than the cutoffs considered in the forward direction here. The new point is a reverse implication without assuming radial regularity of the full law or monotonicity of the cutoff.

Use the additive model μ for −log(φ(n)/n): independent bits B_p with P(B_p=1)=1/p, weighted by a_p=log(p/(p−1)). Let ν_m be the law of the sum through p≤m. Fix t>0, a finite λ≥0, and any real cutoff schedule Y(m)≤m with log Y(m)/log m→1. For h=1/m, the flat local tangent

    μ(t+hI)/h → λ |I|     for all bounded intervals I

holds if and only if the same statement holds for ν_{Y(m)}. The schedule need not increase. Translating back to the totient ratio only rescales the positive derivative by the usual change of variables.

## A local Palm estimate

Write r=1/m, W=t+rI. Suppose the law ν_m has radial mass ν_m([t−v,t+v])≤Cv for r≤v≤r_0. Then the mass of W coming from at least one selected prime in (Y,m] is

    O_I(C r · (1+log(m/Y))/log(Y²/m)),

once Y²/m grows polynomially. Indeed, conditioning on the p-bit and dominating the removed-bit law by (1−1/p)^(-1)ν_m bounds its contribution by (p−1)^(-1)ν_m(W−a_p). For p∈[P,2P], all these shifted intervals lie within O_I(1/P) of t. A point can belong to at most O_I(rP²/log(rP²)) such intervals: the permitted p form an interval of length O_I(rP²) by a'(p)=−1/[p(p−1)], and the usual uniform prime-interval upper bound applies. See [Montgomery–Vaughan, The large sieve](https://doi.org/10.1112/S0025579300004708) for the needed Brun–Titchmarsh bound. Integrate the multiplicity against ν_m, whose mass on the region is O_I(C/P), and multiply by O(1/P). Summing the dyadic bands gives the estimate. For the stated Y this is o(Cr). Also P(no selected prime in (Y,m])=1−o(1), by the prime harmonic sum.

The tails satisfy E T_{>m}=O(1/(m log m))=o(r). Whenever a truncated law has the radial bound, convolution by this independent nonnegative tail preserves its tangent on O(r) windows. To check both sides, use inner and outer windows with endpoints moved by εr on T≤εr. On T>εr the radial bound around t gives O(T+r) for the shifted window until T is a fixed small constant; the rest is bounded trivially and Markov's inequality controls it. The error is o(r) for fixed ε, and then let ε→0.

## Reverse implication: bootstrap the missing radial bound

Assume only the flat tangent for ν_{Y(m)}. Fix M large, h=1/M, a small fixed r_0>0, and

    C_M = max(1, sup_(h≤r≤r_0) ν_M([t−r,t+r])/r).

For small r in that range put m=1/r≤M. Write ν_M=ν_m*T with T supported on [0,∞) and E T=o(r), uniformly in M≥m. Since P(T≤r)≥1/2 for small r, independence gives
ν_m([t−v,t+v])≤2C_M(v+r) for v≥r with v+r≤r_0. Apply the Palm estimate to ν_m at radius r with cutoff Y(m), on the interval [t−2r,t+2r]. Its no-middle-prime component is O(r) by the assumed prefix tangent, and the other component is o(C_M r). On shifting this back to ν_M([t−r,t+r]), the portion T≤r is bounded by that interval at ν_m. The portion r<T≤r_0/4 costs O(C_M E(T+r;T>r))=o(C_M r), and T>r_0/4 costs o(r) by Markov. Thus, uniformly at all sufficiently small radii r≥h, the normalized bound is O(1)+o(1)C_M. Larger radii have a uniform trivial bound. Taking the supremum and choosing the small-radius cutoff once and for all absorbs the o(1) term into the left side, yielding C_M=O(1).

Now use the Palm estimate at m=M, with this uniform bound, to remove the middle primes from the actual tangent windows. The no-selection probability tends to one, so the assumed ν_Y tangent implies the ν_M tangent. The independent tail argument then gives the μ tangent. Conversely, if μ already has a tangent, convolving ν_m with a tail which is ≤r with probability tending to one yields the radial bound for ν_m (on all tested radii ≥r). Inner/outer window comparison with its o(r)-mean tail transfers the tangent from μ to ν_m. The same Palm estimate then transfers it to ν_Y.

## Rare marked tail patterns

Under the equivalent finite-tangent hypotheses, a stronger relative consequence survives even for very unlikely finite patterns. Prescribe any finite collection of bits at p>Y, with prescribed one-bits of total shift at most K/m for fixed K. The conditional mass of t+I/m is

    λ |I|/m + o(1/m),

uniformly over all such patterns. Do not divide by the probability of the pattern: remove the prescribed bits, translate by their fixed bounded shift, and use independence. The bit-removed law has the same radial upper bound uniformly: recover the full law by convolving with the omitted-bits sum, which is ≤1/m with probability 1−o(1) because omitted middle bits vanish together with that probability and the remaining far tail has o(1/m) first moment. Apply the same Palm overlap argument to all unprescribed middle primes. Their absence leaves ν_Y convolved with an arbitrarily thinned far tail, so the window has the known tangent, uniformly under bounded translation on the rescaled axis. This proves the assertion also when the original pattern probability is arbitrarily small. For positive λ it gives relative product probabilities conditional on a landing.

The shared variable matters: the radius r chooses a fresh prefix cutoff m=1/r in the bootstrap, but every radial estimate is paid in the one fixed ν_M chart. This is why a nonmonotone cutoff schedule is allowed, and why the result still stops short of ruling out the tangent itself.
