# From a cycle to a whole core: the parity window remembers the cut code

The [cycle Gaussian window](https://github.com/eliottcassidy2000/math/blob/95ae6bbe9c5c7a3aa81d4a919dcf792d394f8757/research/euler-cycle-parity-mixing-joint-gaussian-window.md) is the single-cycle case of a finite-core limit. Fix a connected finite loopless graph H, allowing parallel edges. Subdivide each core edge e into a path P_e. On each subdivision edge j independently place a sign bit of mean η_j. Observe only the vertex XOR boundary. Comparison is to uniform on even vertex masks.

Identify the cycle space C of H with the multiplicative sign patterns σ on core edges having an even number of minus signs incident to every core vertex. Every kernel element of the subdivision boundary map is constant along each path, and arbitrary there subject to these same core conditions. Given a uniform edge representative with independent Rademachers ε_j, the exact observed likelihood relative to uniform is

    g = [∏_j sqrt(1−η_j²)] · (1/|C|) Σ_(σ∈C)
                 exp( Σ_e σ_e Σ_(j∈P_e) atanh(η_j) ε_j ).

This is the average of the product edge likelihood over all representatives of the observed boundary. It is a graph statement, not a model for consecutive primes.

## Finite-core Gaussian limit

Suppose max |η_j|→0 and Σ_(j∈P_e) η_j²→t_e<∞ on each core edge. Path sums are independent. The bounded triangular-array central limit theorem gives their joint convergence to independent √t_e Z_e, including degenerate zero-energy paths by the variance bound. The prefactor tends to exp(−Σt_e/2). Thus

    TV → (1/2) E |G−1|,
    G = exp(−Σt_e/2) · (1/|C|) Σ_(σ∈C) exp(Σ_e σ_e √t_e Z_e).

The convergence of expectations follows from the exact second moment: square the representative average, use independence, and replace the product of two uniform cycle patterns by a single uniform cycle pattern. The result is bounded by exp(Σ_j η_j²). In the limit this gives

    1 + χ² = (1/|C|) Σ_(σ∈C) exp(Σ_e σ_e t_e)
           = (∏_e cosh t_e) Σ_(D a cut mask of H) ∏_(e∈D) tanh t_e.

For the second identity, expand exp(σ_e t_e)=cosh t_e+σ_e sinh t_e. A product of signs averages to zero unless its edge set lies in the orthogonal cut space. Thus the crossover retains more than the total energy: it records how that energy sits on the cuts of the core.

## The first genuine junction: a theta

For r≥2 parallel core edges (an r-path theta after subdivision), write a_i=√t_i Z_i. The hidden path flips are all r-sign patterns with product +1. Consequently

    G = exp(−Σ_i t_i/2)[ ∏_i cosh(a_i) + ∏_i sinh(a_i) ],
    1+χ² = ∏_i cosh(t_i) + ∏_i sinh(t_i).

For r=2 the bracket is cosh(a_1+a_2), so only total energy matters, as in the cycle. Already for r=3 the finite-window experiment is different: for total energy T, concentration on one path gives χ²=cosh(T)−1~T²/2, while splitting equally gives χ²=cosh(T/3)^3+sinh(T/3)^3−1~T²/6. This distinguishes the limiting likelihood laws; the TV limit is the expectation displayed above, not claimed to have the same ratio.
