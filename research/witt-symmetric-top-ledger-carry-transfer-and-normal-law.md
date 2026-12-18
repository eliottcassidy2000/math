# A carry transfer for the integral symmetric collision ledger

[Hadamard’s integral top-pairing ledger](https://github.com/eliottcassidy2000/absolute-shtuka/blob/56dcf090bb270ded64d30d994488b9ef17a895ef/sources/witt-symmetric-collision-contextual-top-pairing-digit-blocks.md) gives one Smith valuation per exponent histogram. The following counts *all* valuations without enumerating the histograms. For four exponent levels and an all-ones binary axis count it also gives a limiting law, and sharp formulas at both ends of the precision ladder.

For n slopes and q exponent levels write
```
H_{p,q,n}(z) = sum_{c_0+...+c_(q−1)=n} z^v,     v = ν_p(n! / ∏ c_j!).
```
If a is the next base-p digit of n, a column of q summand digits with incoming carry i and outgoing carry j has sum a+p j−i. The number of such columns is the coefficient of t^(a+p j−i) in (1+t+...+t^(p−1))^q. Give this transition weight z^j. Start and end in state 0, and multiply the digit matrices in low-to-high order. Carries lie between 0 and q−1; entries outside the digit polynomial's support are zero. This enumerates each ordered histogram tuple once, since the entire digit alignment is unique and each coordinate is ≤n. Moreover sum(j) across columns is its multinomial valuation: summing the digit-balance equations gives Σ_j digitSum(c_j)−digitSum(n)=(p−1) times total outgoing carry. Thus the coefficient of z^v counts directions becoming readable mod p^(v+1).

## Binary n=2^a−1, fourth-power truncation

The only reachable carries are 0,1,2. All digits are 1, so the valuation polynomial is the (0,0) entry of T(z)^a with
```
T(z) = [ 4    4z    0  ]
       [ 1    6z    z² ]
       [ 0    4z    4z²]
```
At a=3 this returns 64+32z+24z². At every a≥2 there are 4^a valuation-zero directions and (a−1)4^(a−1) valuation-one directions (one excursion 0→1→0 and otherwise zero). For a≥4 the largest valuation is 2a−4 and its coefficient is 4^(a−2). Indeed the largest possible intermediate carries are 1 on entering and leaving the middle run and 2 at every position between them, and this single state word is attainable. Its transition weights give the stated count. The small cases a=1,2,3 have maximal valuations 0,1,2 respectively.

There is also a bulk law. Choose a histogram uniformly from the ordered compositions of 2^a−1 into four parts. Its valuation V satisfies
```
(V−a)/sqrt(a)  tends in distribution to the standard normal law.
```
To check the parameters and convergence, T(1)/8 is a positive-power stochastic matrix whose stationary vector is (1,4,1)/6. The centered carry f(i)=i−1 has eigenvalue 1/2 and stationary second moment 1/3, so the stationary covariance at lag j is (1/3)·2^(−j). The variance per step of its sum tends to (1/3)(1+2Σ_{j≥1}2^(−j))=1. For a short self-contained passage to the pinned bridge, let P_t=T(exp(t))/8. Its simple leading eigenvalue λ(t) and its spectral projection are analytic near zero, and the other eigenvalues have modulus bounded strictly below one there. Therefore the (0,0) entry of P_t^a is λ(t)^a times a nonvanishing analytic prefactor plus an exponentially decaying remainder. The same expansion holds for stationary start and unrestricted finish; differentiating its log at zero identifies (log λ)'(0)=1 and (log λ)''(0)=1 by the stationary first and second moments above. The pinned-bridge mgf is (P_t^a)_(0,0)/(P_0^a)_(0,0); putting t=u/sqrt(a) and centering yields exp(u²/2). The endpoint conditioning changes only the analytic prefactor and not the limiting law. This counts precision requirements across finite ambient directions, not randomness of actual arithmetic witness coefficients.

## Three archive connections

* [An old tournament subset-deck census](https://github.com/eliottcassidy2000/math/blob/bfabba66c8cb5d43c2741370985de5245307d173/05-knowledge/results/tournament_subset_deck_hierarchy_scout_codex_20260821.out) distinguishes named labeled fibers from their orbit counts. Here the columns treat exponents as named coordinates of a histogram; the binomial total is not a tournament orbit count.
* [Radix absorption at the tetrahedral boundary](https://github.com/eliottcassidy2000/math/blob/bfabba66c8cb5d43c2741370985de5245307d173/05-knowledge/results/four_probe_tetrahedron_absorption_radix_carry_20261208.md) suggests making the carry a finite state rather than treating each digit as independently recoverable.
* [The exact inverse-strip count](https://github.com/eliottcassidy2000/math/blob/5f84e223f4dce71ee5a0bab6974e178f007e2a8a/research/gilbreath-inverse-strip-two-mirror-boxes.md) likewise uses a marked seam. In this integral ledger the state is a base-p carry, not an unsigned prime-gap fold, and the normal law only concerns the uniform histogram model.
