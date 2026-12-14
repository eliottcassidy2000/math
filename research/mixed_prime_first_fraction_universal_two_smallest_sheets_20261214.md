# The first mixed-sheet fractional cost for every bank

**Theorem.** Let S be a finite bank of at least two distinct sheet primes and let p<q be its two smallest. Normalize exact minimum discrepancy degrees by H=2^(|S|−1)∏S. Through K=p+q+1/2, the entire oriented spectrum is the ordinary overpartition spectrum at the integers, plus exactly two discrepancies at K, exchanged by global sign. In particular p+q+1/2 is the first fractional cost, regardless of prime separation or any additional sheets in the bank. With only one sheet the spectrum stays integral by the one-direction theorem.

This sharpens the [separated-pair theorem](https://github.com/eliottcassidy2000/math/blob/dd550e1a240bd6adcc95c94b70977b881a98d327/research/mixed_prime_fresh_sheet_invariance_and_separated_first_fraction_20261214.md). Use the [exact bounded-core norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md) and the [one-axis signed-part bijection](https://github.com/eliottcassidy2000/math/blob/9c38a4531f38e025335ef02cdaf79b1b3edd2518/research/mixed_prime_collision_overpartition_bijection_20261214.md). The underlying atlas distinction is [coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md): first isolate where two directions can coexist, then charge the discrepancy in their marked prefixes, not the two separate directional norms.

## 1. A mixed high cell costs at least a product

Use normalized b-block arrays A on all t=|S| axes; e=0,1 are low levels, and e≥2 are high. Array entries are divisible by ∏s^max(e_s−1,0), each line sums to zero, and normalized cost is b/2^t times the sum of maxima of incoming-plus-outgoing absolute prefixes. In particular the maxima dominate |A|.

If a cell is high on two primes u<v, fix those two coordinates. The resulting nonzero (t−2)-array has zero line sums in every remaining direction and hence at least 2^(t−2) nonzero sites. Each is divisible by uv. First sum along the u-direction at the fixed v-coordinate, then along v: the full absolute mass is at least four times that of the fixed slice, since the other levels of any zero-sum line must cancel the fixed entry. Thus the full cost is at least b·uv. For all distinct primes, pq>p+q+1/2 (including 2 and 3), so no cell is jointly high anywhere under this budget.

## 2. Two individually high directions already cost their sum

Suppose a block has a high level on u and on v, with u<v. Read the v-direction alone. Its level-zero slice A₀ contains a nonzero high-u cell: the high-u line along v has only its first two entries available, which cancel each other. By fixing that high u-level in A₀ and summing the other levels of u, the absolute mass of A₀ is at least 2^(t−1)u. Independently, take the highest nonzero v-level. Its absolute mass is at least 2^(t−1)v. The v-direction counts the outgoing prefix at level zero and the prefix just before the highest level separately, with the latter equal to minus that highest slice. Therefore the v-direction alone costs at least b(u+v).

Under K this forces b=1, {u,v}={p,q}, and no third high direction. All axes except p and q then factor out exactly as alternating binary copies: their sitewise contribution is |A|, never larger than the retained maximum. A mixed block uses up at least p+q, so there is no other nonzero block beside it.

## 3. Rigid mixed profiles at the integer and the following half-unit

In the remaining two-axis array, a q-level ≥3 costs at least q²>K. Thus denote its columns by A₀,A₁,A₂. The q-direction costs (||A₀||₁+||A₂||₁)/2. The first term is at least p, the second at least q. Each is integral (each column sums to zero), so both are forced to equality by K. The highest column is therefore exactly (q,−q,0,…) after changing global sign if needed: only p-levels 0,1 are allowed there, and the two nonzero sites have magnitude q. The first column has exactly one high cell of magnitude p, necessarily at p-level 2; any additional high site or larger magnitude could not attain the mass bound. Thus write
```
A₀ = (x,y,z),   z = ±p,   x+y=−z,   x,y of the same weak sign,
A₁ = −A₀−A₂.
```
With q>p and |x|≤p, the sitewise comparisons give extra cost |x|/2 in column zero and max(x,0)/2 in column one, with zero elsewhere. For the check, at the middle site of column zero the two directional costs are |x|+p and |y|. At the middle site of column one they are q+x+p and q+|y|. Boundary sites in either p-row or q-column do not add any extra. This calculation is the same as in the separated-pair proof, but the joint-high exclusion and two-prefix budget above now justify its hypotheses for all banks.

The integer p+q has x=0, leaving two choices of sign for z and two for the orientation of A₂. At K the only choice with the displayed orientation is x=−1,z=p, giving
```
−1       1−q       q
1−p      p+q−1    −q
 p       −p         0 .
```
The only opposite orientation is its negative. This also constructs the unique unoriented fractional footprint for every bank.

## 4. Exact counts, not just the first fractional threshold

When a block has at most one high axis, it has the signed-part bijection by keeping that axis and factoring out all binary ones; an entirely binary block gives only the ordinary part size b. A high axis r corresponds exactly to the presence of a signed prefix part b·r^e with e≥1. Under K no occupied part size can be divisible by two sheet primes, since it would be at least pq>K. In the signed-part census, the only possible same-block occupancy of two different prime directions is therefore one part p and one part q in b=1, with no other parts. The four independent signs of those two parts match the four integer mixed profiles from step 3. All other signed-part choices retain the usual bijection. This proves the overpartition counts through p+q and accounts for the sole fractional pair in the following half-unit.

The statement concerns the finite exact mixed-prime collision model, not noisy reconstruction or the graph gap in Erdős #600.
