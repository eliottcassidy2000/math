# The simultaneous powerful-tail exponent is a fractional cover

Take a fixed set of integer offsets I and any finite family of nonempty subsets W_j⊂I, with fixed positive threshold exponents a_j. In the limiting natural-density law over starts, ask that ∏_(i∈W_j) B₂(n+i)≥T^a_j for every j. Define
```
τ = min Σ_i u_i, with u_i≥0 and Σ_(i∈W_j) u_i ≥ a_j for every j.
```
Then the probability of simultaneous exceedance is **T^(−τ/2+o(1))**. In fact the lower bound loses at most a fixed power of log T. For interval windows on the ordered integer line, τ is the maximum total weight a_j of a pairwise disjoint subfamily. In the equal-threshold case it is just the maximum number of disjoint windows. This extends the two-window power in [Littlewood's overlap law](https://github.com/eliottcassidy2000/math/blob/dc3daf0acda6479ee4d8f9d33660e29592c17afe/research/littlewood-erdos367-935-overlapping-powerful-window-joint-tail.md) to arbitrary overlap patterns, not its finer logarithmic constant.

## Dual cover is an upper certificate

Take an optimal LP dual (b_j≥0 with Σ_(j:i∈W_j)b_j≤1), so Σ_j a_j b_j=τ. For any fixed ε>0 less than 1/2, on the required event,
```
∏_i B₂(n+i)^[(1/2−ε) Σ_(j:i∈W_j)b_j] ≥ T^[(1/2−ε)τ].
```
The expectation on the left is finite under the independent-prime Haar law. Above the finite offset diameter, one prime can mark only one site, and the local correction away from 1 is O(p^(−1−2ε)). At a small prime the higher valuation is unbounded at only one site at a time, giving a convergent geometric moment. Markov proves O_ε(T^(−(1/2−ε)τ)). The Haar law itself requires only CRT and the summable p² tail, as in the linked note.

## Named square marks give a matching lower certificate

Take an optimal primal vector u. For each active site i (u_i>0), assign a separate positive-density prime progression, disjoint from all the other assigned progressions. This is possible using distinct nonzero classes modulo one prime bigger than |I|. At site i keep only assigned primes in [T^(u_i/2),2T^(u_i/2)]. For large T they exceed the entire offset diameter; any event p²|n+i supplies B₂(n+i)≥T^u_i. At fixed i the probability of at least one such event is asymptotic to the sum of p^−2 over that bank by CRT and inclusion-exclusion; the prime number theorem in that fixed progression makes this ≍T^(−u_i/2)/log T. Distinct site banks use disjoint primes, hence the site events are independent in the Haar law. The product gives ≫T^−τ/2/(log T)^d where d is the number of active sites. This is sufficient for all windows, with no assumption of independence at primes omitted from the banks.

For interval windows the incidence matrix has the consecutive-ones property in each window column, hence is totally unimodular. For completeness one may orient signs alternately along any chosen subset of ordered site rows; each interval column then has signed sum 0 or ±1, the Ghouila-Houri criterion. The dual with unit capacities therefore has a 0–1 optimum, precisely a weighted disjoint interval subfamily. For arbitrary subsets that simplification can fail. For instance the three edges of a triangle have τ=3/2, yielding exponent 3/4, not an integer half.

This is a statement about limiting natural density with T→∞ afterwards. It does not bound the largest power parts in individual windows and does not settle #367(i) or #935(i). Its combinatorial certificate distinguishes shared sites from marginal window counts, just as marked overlaps do in the tournament and strip models.
