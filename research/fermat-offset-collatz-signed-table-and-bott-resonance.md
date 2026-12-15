# A one-sided Collatz chart and the migrating Fermat norm resonance

Combine the [signed odd multiplication-table bridge](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_collatz_norm_clock_20261115/TABLES.md), [three neighboring offset tests](https://github.com/eliottcassidy2000/math/blob/4a6a568a88e9096e89532d47e261e3ae28360b22/research/fermat-orientation-three-neighbor-odd-prime-sieve.md), and [Fermat/Bott marked clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fermat-bott-clock/README.md). Two exact operations result: choosing the sign of the shallow Collatz chart, and transporting the depth of the local norm at its three marked neighbors.

Let n≥2, M=2^(2^(n−1))=S², and b²=2Mh−h²+1. Restrict first to odd offsets h>1 coprime to 3. In the old table chart write h=6d+ε, ε=±1, so d=(h−ε)/6. This is a formula for the odd *target* h; its two sources are 4d+ε and 8d+ε and the latter has modulus 1 or 7 mod 8 according to ε. Now M≡1 mod 3. Consequently b²≡2ε mod 3, so **only ε=−1 survives**. Actual offsets in this chart use the 7 mod 8 table and d=(h+1)/6, not the opposite chart:
```
4d−1  --(3t+1)/2-->  6d−1  <--(3t−1)/4--  8d−1.
```
These are exact divisions ending at an odd number, so their 2-adic lengths really are one and two. The two neighbor tests become: every odd prime of d is 1 or 3 mod 8, and every odd prime of 3d−1 is 1 or 7 mod 8. For n≥3, reducing b² mod 16 gives h≡±1 mod 8 and hence d≡0 or 3 mod 4. In the same range, M≡1 mod 5 and b²=2−(h−1)² mod 5 forces h≡0 or 2 mod 5, equivalently d≡1 or 3 mod 5. At 3 the h+1 local norm depth is exactly 1+v₃(d). Offsets divisible by 3 or even offsets were excluded only from this chosen chart, not from the original Fermat question.

## Exact local depth, including the resonance

Keep γ∈{−1,0,1} as a neighbor label; do not merge it into a Jacobi product. For ±1 use
```
b²−2M = (h−1)[2(M−1)−(h−1)],
b²−1  = h(2M−h),
b²+2M = (h+1)[2(M+1)−(h+1)].
```
For an odd ℓ and k=v_ℓ(h+γ)>0 with γ=±1, put a=v_ℓ(M+γ). The valuation of the corresponding norm is exactly k+min(k,a) if k≠a. If k=a, it is
```
2k + v_ℓ( 2(M+γ)/ℓ^k − (h+γ)/ℓ^k ).
```
So equal depths need a named comparison of the two leading digits, not just more reductions of the same compressed sign. At the center v_ℓ(b²−1)=v_ℓ(h), because ℓ never divides M; exactly one of b−1, b+1 carries that full valuation. For the ± neighbors, in a branch that splits, the derivative of the square polynomial at either unit root is a unit: once the sign of the root is fixed, the norm valuation is also the exact root-approach depth.

The distinguished primes have a literal order-of-doubling clock. If ℓ divides F_j then ord_ℓ(2)=2^(j+1). For n=j+1 it divides M+1=F_j and can add depth to the h+1 norm; for n≥j+2 it divides M−1=∏_{i≤n−2}F_i and can add depth to the h−1 norm. The prime-power exponent migrates **once**, then stays exactly v_ℓ(F_j), since the subsequent squarings multiply M−1 by an ℓ-unit. No other prime can add depth. At p=3, our minus chart forces h+1 divisible by 3 but M+1≡2, so the earlier center/neighbor formula yields precisely v₃(h+1)=1+v₃(d). For j≥2 all prime divisors of F_j are 1 mod 8 by their doubling order, so each side permits the Legendre sign but cannot interchange its depth data.

The Bott-labelled comparison here is the exact eight-residue sign/halving table and the order-of-doubling filtration, not a proof that topological KO periodicity supplies an arithmetic height bound. This complements the independent [square-root offset sieve](https://github.com/eliottcassidy2000/math/blob/6c743ffc7933dceeb6d5ff33e9d789878b3ff6c6/research/fermat-orientation-uniform-square-root-offset-sieve.md). Neither the signed chart nor the migrating local depth forces a second orientation.
