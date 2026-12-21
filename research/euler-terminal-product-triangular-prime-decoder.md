# Terminal-order prime decoding needs a factorization theorem, not a dyadic interval

The [parallel timer order decoder](automorphism-tower-e2-terminal-order-ruler-and-parallel-memory.md) assumes the isolated ordinary product identity, then reads each height from a prime valuation of the final order. Its numerical decoding step actually works for **any distinct odd primes**, whenever the final order has that product form (whether from a true separated tower or just a formal product of local terminals).

Let p₁<⋯<pₙ be the specified primes and C be the product of the fixed companion orders. For the terminal product of the e=2 local timers,
```
N/C = 2^(Σ(T_i−s₂(T_i))) ∏ [p_i³(p_i−1)²(p_i+1)]^(T_i).
```
An odd prime divisor of p_i±1 is strictly smaller than p_i: both neighbors are even and no odd prime dividing them can exceed (p_i+1)/2. Hence
```
v_(p_i)(N/C)=3T_i+Σ_(j>i) (2v_(p_i)(p_j−1)+v_(p_i)(p_j+1))T_j.
```
This upper triangular integer system has diagonal 3. Solve descending from the largest prime, with no search over height vectors or use of the 2-adic factor. The dyadic interval is a useful criterion to prove ordinary dynamical independence, but it is not required for uniqueness of the scalar product-order code. For 5 and 11 the formal decoder is
```
T_11 = v_11(N/C)/3,
T_5  = (v_5(N/C)−2T_11)/3.
```
The mixed 5–11 tower develops an actual cross shear at rung two, so its unknown terminal order must not be put into the above identities unless product behavior has separately been proved.

As a consistency test for a candidate output N, the descending calculation must yield admissible integer heights at all marked primes; then compare the 2-adic, unmarked-prime and total factors to the reconstructed product. An incompatible reading certifies departure from the product-order model; a compatible order does not prove that the groups or tower dynamics agree. This keeps the arithmetic read separate from the ordinary group transition, in the same sense as the gap/marked-seam distinction.
