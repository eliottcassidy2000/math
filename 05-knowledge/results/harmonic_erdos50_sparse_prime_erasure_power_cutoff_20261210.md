# Erdős 50: arbitrary sparse prime erasures below the power cutoff

December 10, 2026. The [fixed-power deconvolution](https://github.com/eliottcassidy2000/math/commit/658f559f34a9140d199ad2ad4a994df0489dd101) and [conditional Poisson bands](https://github.com/eliottcassidy2000/math/commit/c941e923bfc9ffa5a87473fcd5ab3860fd333014) naturally stop at exponent 30/43, where they need a short-interval prime asymptotic. An arbitrary sparse mask of further primes need not stop there: it can reach **any fixed exponent above 1/2**. For that task an upper bound alone suffices. The conclusion is uniform for all bounded tests in a fixed window, not just Lipschitz tests.

Let a_p=−log(1−1/p), and let μ be the full distribution of the independent Bernoulli(1/p)-weighted sum. Assume its distribution function has finite derivative λ at t. Fix 1/2<β<α<1 with α>30/43. Let ν be its prefix law through Y=h^(−α). Erase any set D_h of primes between h^(−β) and Y, and call the remaining prefix law ν^D. Write L=log(1/h). For dyadic jump shells s≤a_p<2s, s=2^j h, put
    W_s = Σ_(p∈D_h, s≤a_p<2s) 1/(p−1),
    K_h = Σ_s min(s W_s/h, 1/L),
with only nonempty shells included. Then for any fixed A>0 and W=[t−Ah,t+Ah],
    sup_(|g|≤1, supp(g)⊂W) |∫g d(ν−ν^D)| ≪_(A,α,β,t) h K_h.
Consequently if K_h→0, the masked prefix has the same Lebesgue tangent λ dx. In particular one may erase *all* primes in any o(L) distinct jump shells, or any subset of those primes. The shells may be chosen dependently on h and t, with no distribution hypothesis on the mask. For example, one may erase a full factor-exp(√L) neighborhood of h^(−β′) for any β<β′<α.

## Proof by reinstating the marked coordinate

The original prefix ν has centered mass O(R) for R≥h near t. Indeed the event of no selection between Y and 1/h has probability bounded below by dyadic prime upper bounds, and the remaining independent tail exceeds h with probability o(1) by its first moment. Thus ν([t−R,t+R]) is bounded by a constant times μ([t−R,t+R+h]), which is O(R). This also follows from the local bound in the power-cutoff proof, before its asymptotic step.

In a sample from ν let E be the event of at least one selection from D_h. For p∈D_h, conditioning it to be selected and then reinserting its zero contribution in ν, positivity gives
    P(Z∈W, B_p=1) ≤ (p−1)^−1 ν(W−a_p).
Sum this inequality over p. In a fixed shell of jump size s, the points z at which W−a_p can contribute lie in a centered interval about t of radius O_A(s), of ν-mass O_A(s). For each such z, the allowed primes with z+a_p∈W lie in an interval of length O_A(h/s²), all comparable to 1/s. The logarithm of the enlarged interval length is ≫_β L, because β>1/2. The Brun–Titchmarsh upper bound with modulus 1 bounds their total reciprocal weight by O_A(h/(s L)). The trivial estimate for a masked subset is W_s instead. The shell therefore contributes O_A(min(s W_s,h/L)). This proves P(Z∈W,E)≪hK_h. The same reasoning works with the full law μ in place of ν.

Independently P(E)≤Σ_s W_s≪K_h: each s occurring here is ≫h, and a full dyadic prime band contributes W_s≪1/L by Chebyshev. The probability P(E^c) is bounded below uniformly since the total reciprocal mass between h^(−β) and Y is O_β(1). The measure ν splits into P(E^c)ν^D plus the law on E. On W, the lost normalization costs at most P(E)ν(W)/P(E^c)=O(hK_h), and the marked mass costs O(hK_h). This proves the uniform bound. Apply the fixed-power tangent theorem to ν to get the stated limit for ν^D.

At a positive finite derivative, conditional on Z∈[t+ah,t+bh] for fixed a<b, the chance that even one erased prime is selected is O(K_h), by the same marked bound for μ. Thus erasing these lower sparse shells also leaves the existing conditional Poisson law of disjoint **higher** prime bands unchanged. This is a deletion principle for prescribed sparse masks, not a way to remove a whole fixed exponent interval below 30/43. It narrows which patterns could jointly support a nonzero tangent without proving that such a tangent is impossible.
