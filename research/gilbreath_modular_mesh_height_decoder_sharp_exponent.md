# A fixed coarse modular menu can recover the unwrapped height

A [reusable prime menu](https://github.com/eliottcassidy2000/each-problem/blob/41c6f954271ba69733c784fdc2b48459566e2a6d/gilbreath/reusable-short-prime-menu-for-coarse-meshes.md) finds one clean modulus for a collection of already known heights. A different use of the same incidence estimate recovers an *unknown* height from coarse modular bins. The number of readings is constant in the ambient scales, and the exponent is sharp even with corrupted or erased readings.

## Finite claim

Fix an integer amplitude a in [−B,B], a prime band [Q,2Q] with P primes, a bin width at most T, and additive circular reading noise at most η. A reading gives the bin containing the noisy residue a mod q. The q-circle can be partitioned into ceil(q/T) such intervals. Allow f false readings and e erased readings, from R≤P distinct known moduli. Put M=ceil(T+2η)≥1 and s=R−2f−e≥1. Suppose B>M, and put
```
b=min(P, floor((4M+1) log(2B+3M)/log Q)).
```
If
```
(ceil(2B/M)+1) binom(R,s) (b/P)^s < 1,
```
there is a fixed R-prime menu on which every such height is recovered to an interval of diameter at most 2M, even when errors, erasures and noise are adversarial.

For proof, take a positive difference d≤2B between candidate amplitudes. If d>2M, round it up to a multiple g of M. Then g>2M, |g−d|<M, and all primes with dist(d,qZ)≤M divide the nonzero product of g−u for integers |u|≤2M. This product has at most b prime divisors in the band, since g≤2B+M. There are at most ceil(2B/M)+1 grid points, not O(B). Randomly sampling different menu entries without replacement and taking a union bound shows that each such grid point hits at most s−1 bad entries on one fixed menu. In particular any candidate pair more than 2M apart can jointly fit at most s−1 readings: two amplitudes compatible with the same noisy bin have modular difference at circular distance ≤T+2η. Each candidate fits at least R−f−e un-erased readings, so together they fit at least s. This is a contradiction. Take the hull of the feasible candidates; the true amplitude belongs to it. Exhaustive search is enough for existence and constructive decoding; one may select the menu deterministically by conditional expectation over the grid-point/s-subset incidences.

## Sharp exponent, including faults

Put L=log X, Q=L^α, T asymptotic to L^β, η=O(T), B asymptotic to L^γ with γ>β and α>β, and keep R,f,e fixed. The prime number theorem gives b/P=O(L^(β−α) log L). Hence the sufficient inequality holds whenever
```
(R−2f−e)(α−β) > γ−β .
```
Conversely select Ω(B/T) amplitudes separated by more than the permitted output diameter. Even taking zero noise and canonical bins, their words must have Hamming distance >2f+e. Otherwise erase up to e disagreements and split at most 2f remaining disagreements into two sets of size at most f, making one response consistent with two far-apart heights. Thus deleting any 2f+e positions leaves an injective code on the separated amplitudes. Only O(Q/T) bin values exist per prime; multiplying over the s remaining positions proves s(α−β)≥γ−β. This matches the exponent except for equality. The rounding grid is what removes β from the exponent that would result from a union bound over all integer heights.

There is a simple deterministic two-modulus endpoint example, with no need for primality. Take q and q+g with integer g>2M, and K=floor((q+g−2M−1)/g)≥1. If M<d≤qK+M and d is within M of both modulus lattices, write d=qk+u, |u|≤M; then 1≤k≤K, but gk is strictly farther than 2M from (q+g)Z. This is impossible because d mod q+g is represented by u−gk. So two nearby moduli separate all differences in that range, of order Q²/M for g=Θ(M). Example: 101 and 107, M=2, resolve all differences 3 through 1,719. This respects the exponent B/T≈(Q/T)² at equality for suitable deterministic moduli.

## Scope of a Gilbreath application

Use one fixed menu for every labeled height or distance in a named [short-span window](https://github.com/eliottcassidy2000/math/blob/ea5d3b9c7d86b37cb1d3c2b12fa1cb766d5f3408/research/gilbreath_true_prime_coarse_mesh_growing_depth_uniform_sieve.md); the guarantee is uniform across amplitudes, so no extra menu length is charged for multiple labels. If the available read channel supplies only modular threshold bins, the decoder now returns the original unwrapped height to a constant mesh accuracy. The noise budget also covers perturbed actual prime positions after folding, if the per-height perturbation is bounded by η. Widen the separation constant if the next step needs an ordering among decoded heights. This is distinct from the [preassigned modulus avoidance bank](https://github.com/eliottcassidy2000/math/blob/46634bdaf0b57a087d81adb8db68bb1676a2583e/research/gilbreath_growing_depth_preassigned_composite_modulus_bank_20261215.md): no residue is required to avoid zero, and no prime model is needed to decode. It supplies neither the signs nor an integer-height bound at the prime-2 wall.
