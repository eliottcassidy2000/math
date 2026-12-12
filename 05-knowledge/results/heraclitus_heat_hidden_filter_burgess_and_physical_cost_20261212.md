# Saturated heat fields force a full small-divisor range

Work at the **minimum visible mass** for a fixed-degree real phase field of prime conductor p. The [saturated-price theorem](https://github.com/eliottcassidy2000/math/commit/24d011ca943e58d895c3249d8bbfe6e07e681081) shows that for fixed degree r≥2 and all sufficiently large admissible p, every optimum uses one signed phase coset: for each odd representative t>1 of that coset in [1,p−1], both multipliers t and 2p−t must divide the growing filter G. Here r is fixed and p≡1 mod 2r. We improve the lower bound on the hidden filter and distinguish it from the actual sizes of its growing-block species.

**Uniform result.** For every fixed r and ε>0, throughout those prime conductors the optimum filter is divisible by the lcm of **all odd integers** up to p^(3/4−ε) for sufficiently large p. In particular log G ≫_(r,ε) p^(3/4−ε). This is an exponent improvement over the elementary stretched-exponential lower bound; it does not require uniform distribution of *primes* in the phase coset.

## 1. Multiply each small divisor by a short odd coset representative

Put L=floor(p^(1/4+ε)) for 0<ε<3/4; one may shrink ε to absorb harmless rounding. Every residue coset of the index-r subgroup of F_p^× contains an odd integer ≤L. To see this, expand its indicator in the r characters of the quotient. The principal term on the odd integers up to L is L/(2r)+O(1). For every nonprincipal character, apply [Burgess's character-sum bound](https://doi.org/10.1112/plms/s3-13.1.524) to the initial interval and subtract χ(2) times the sum on the half interval. For any fixed integer j≥1 the resulting bound relative to L is
```
O_j(L^(−1/j) p^((j+1)/(4j²)) log p).
```
Choosing j>1/(4ε) makes this o(1), uniformly in the coset. The sign quotient causes no extra restriction because the subgroup contains −1.

Now fix any odd m>1 with m≤p/L (and hence prime to p). Choose an odd representative a≤L in the desired coset divided by m. The product ma is odd, lies in the desired coset, is >1, and is <p (it cannot equal p). Thus it is literally a forced odd multiplier, and m divides G. This proves the full lcm divisibility. The log lower bound follows from the prime number theorem (indeed Chebyshev suffices).

## 2. Linear logarithmic cost on a positive-density subsequence

For any fixed r one can even make the list of short coset representatives independent of p on a positive-density set of primes. Fix an odd prime ℓ not dividing 2r. Over K=Q(ζ_(2r)), X^r−ℓ is Eisenstein at a prime over ℓ (unramified in K), so adjoining an r-th root of ℓ gives a cyclic extension of degree r over K. The composite is Galois over Q. By [Chebotarev](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf), take primes whose Frobenius conjugacy class comes from a generator over K. Such primes have p≡1 mod 2r, and ℓ^((p−1)/r) is a primitive r-th root in F_p, by reducing the Frobenius action on the chosen r-th root. Thus 1,ℓ,…,ℓ^(r−1) represent all cosets. The preceding argument with this fixed L yields log G≳_r p. The reverse bound log G≪p is immediate for the minimum compatible filter from its forced multipliers, all ≤2p. Thus log G_min=Θ_r(p) on this subsequence. In the quadratic case one can already take p≡5 mod 12 and ℓ=3.

## 3. Physical species cost is a different optimization

For any prescribed odd filter G=∏q^(a_q), a set of growing species has that lcm only if some species contains each full prime power q^(a_q). Splitting a composite species into its coprime prime-power factors weakly reduces the sum of sizes and the largest size, retaining the lcm. Therefore the exact minima *for this G* are
```
one-copy footprint = Σ_(q|G) q^(a_q);
largest species = max_(q|G) q^(a_q).
```
They can be achieved together by taking the prime powers as species. The footprint means one copy per distinct chosen species, not the unbounded number of sites in growing families. In particular the uniform result forces a footprint ≫ p^(3/2−2ε)/log p and a largest species ≫ p^(3/4−ε), since all odd primes ≤p^(3/4−ε) must be represented.

Minimizing G numerically over phase cosets need not minimize the largest species. The prime p=29 quadratic at saturated visible mass gives exact examples:
```
coset reps               filter lcm           one-copy footprint   largest species
1,5,7,9,13,23,25          32,671,363,725       200                  53
3,11,15,17,19,21,27       4,148,431,816,564,035 298                  47
```
For the first row the prime-power species are 9,25,49,11,13,17,23,53; for the second they are 27,5,7,11,13,17,19,31,37,41,43,47. Both rows have the same optimal visible mass; the better choice depends on whether the hidden price is lcm, footprint or the single largest block. No inference about a global shtuka or the exact profile away from the minimum-visible saturation regime is made here.
