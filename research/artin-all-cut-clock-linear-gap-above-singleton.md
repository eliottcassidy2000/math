# A linear lower gap above the singleton bound for all-cut clocks

Let T_r be the minimum total time of any positive r-port all-cut clock. A state is a_i≥0, sum a_i=T, and every nonempty proper cut has zero mean of exp(i sum_{i in cut} a_i). There is **no support-size restriction**. For r≥2,
```
T_r/r ≥ π/2 + 0.015 + (25/r) log(1-0.08^r).
```
In particular the asymptotic budget per port is strictly above the singleton bound π/2. The proof uses one nonlinear test of the whole cut polynomial, and does not require the collision skeleton, a search, or a spectral-zero premise.

## A scalar defect with a sign

Put C=π/2 and φ(a)=a−C(1−cos a)+sin a for a≥0. The helpful strengthening of the usual singleton supporting line is
```
φ(a) ≥ (sin a)^2/2.
```
It suffices to take a in [0,2π], since φ(a+2π)=φ(a)+2π. For a=π+s with 0≤s≤π, write φ=s−sin s+C(1−cos s) and use sin²s≤2(1−cos s). For a=π−s, subtract sin²s/2 and write the result g(s)=C(1−cos s)−s+sin s−sin²s/2. Its derivative on (0,π) has the sign of C−cos s−tan(s/2). With y=tan(s/2)≤1 we have cos s+y≤1+y−y²≤5/4. For y≥1 the map (1−y²)/(1+y²)+y is increasing from 1 to infinity: its derivative is 1−4y/(1+y²)²≥0. Hence g rises and then falls, with both endpoints zero. This proves the claim. Just averaging φ(a_i) gives T≥Cr, but cannot produce the linear gap below.

## Read the entire polynomial at one tilted point

Write z_i=exp(i a_i), q=C−i, K=|q|, and D=T−Cr. At a fixed state, define Φ=Σφ(a_i)≥0. The exact linear balance is ΣRe(q z_i)=Φ−D. Evaluate the cut polynomial at -u q, for u>0 and uK<1. Its expectation is exactly
```
E ∏(1−u q z_i) = 1 + (−u q)^r exp(iT).
```
This identity includes the empty and full cut. It uses every intermediate cut, though all can be summed by size. Positivity of the probability measure is essential for the next comparison.

Use log|1−w|≤−Re w−Re(w²)/2+|w|³/[3(1−|w|)] and |z_i²−1|=2|sin a_i|. The pointwise log of the product modulus is at most
```
uD − (C²−1)r u²/2
+ Σ[−u φ(a_i) + u² K² |sin a_i|] + r u³ K³/[3(1−uK)].
```
The scalar defect bound and a completed square bound each summand by u³K⁴/2. Taking expectations after exponentiating, then using the reverse triangle inequality on the exact expected polynomial, proves
```
T_r/r ≥ C + (C²−1)u/2
         − [K⁴/2 + K³/(3(1−uK))]u²
         + log(1−(uK)^r)/(ur).
```
At u=1/25, K<1.863 and C>1.57 bound the gain strictly above 0.015, and uK<0.08 gives the stated simpler formula. This is a uniform lower bound, not a sharp constant.

## Comparison with the long-port limit

A marked-port gluing of feasible r- and s-port clocks on otherwise disjoint port sets takes independent states and adds the marked times. Every proper cut splits at least one block: a cut that restricted to all or none of each block would have to make the same choice on their shared mark. Its expected phase is the product of the block expectations. Hence T_(r+s−1)≤T_r+T_s. By subadditivity T_r/(r−1) tends to inf_{r≥2} T_r/(r−1); this is the five-port gluing construction iterated, complemented by the lower bound above. The current certified interval for its limit includes
```
[π/2+0.015, 3.0715].
```
The upper endpoint uses the [five-port certificate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e254ff92cd2bdb820e19c9bbf93e00ed4413bc03/sources/artin-five-port-all-cut-12275-12286.md). This is a different limit from the long-spectrum fixed-port cover limit, and neither is an arithmetic Artin holomorphy or GRH proof.

## Archive transfers

- The [Petersen named triple clock](https://github.com/eliottcassidy2000/abstract-structures/blob/9ac0099e058607de5a394af4c4f3296c70992539/abstract-concepts/six-port-petersen-dual-named-triple-clock.md) warns against replacing the full polynomial by the pair marginal. Here every cardinality is used in a single complex evaluation without constraining the state count.
- The [spherical midpoint obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/726c1e09f6776608d1c0e2746bed65c5b9216bb4/concepts/exact-vs-noisy-traces/golden-geodesic-coherent-refinement-and-midpoint-obstruction.md) distinguishes a global read from local equivariance. Here a physical wrap raises φ by 2π, even though z is unchanged.
- The [half-dimensional collision skeleton](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d1daacdae0a057d5676e801de969328717c2ff0c/sources/artin-all-cut-skeleton-all-dimensions.md) reduces linear separators by multiplying before forgetting the simple roots. The same polynomial also supports the new bound via a scalar estimate at one evaluation point, without locating the minimizing contact orbit.
