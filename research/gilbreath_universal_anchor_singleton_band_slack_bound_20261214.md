# Singleton-band slack tightens the universal cubic saving to 0.53649

The [clipped log dual](gilbreath_anchor_bank_weighted_cubic_lower_bound_20261214.md) caps each anchor at weighted cost 3, when adding the largest weight in the row as a credit for a possible singleton word. **Charge the actual singleton instead.** There are too few singleton primes in the narrow interval where three-factor rows can use all their budget. This improves the limsup of the saving relative to 2m/3 to 0.53648989... times the number h of eligible primes ≤T=X^(1/3). It pairs with [the current constructive universal saving ≥0.50613 h](https://github.com/eliottcassidy2000/math/blob/4e22fc7040531357bc1a1ca081048ac56ef3c9a9/research/heraclitus_gilbreath_offline_anchor_cubic_7592_20261214.md). The offline bank that only covers factors before a late corridor is a different model and is not being bounded here.

Use w(p)=clip_[0,1](2/3+log(p/T)/u). Fix u=2 below, but retain general symbols. Write a=e^(−2u/3), b=e^(u/3), and D=(b−a)/u. Let B be the number of anchor rows, m the number of eligible primes ≤sqrt(X), and s=(2m/3−B)/h the normalized saving. The weights are positive on m−(a+o(1))h primes. Define each row's cost as its total weights plus the weight of its *actual* singleton word, if present. No row can have two singleton words and every other prime occurs at least twice, so this cost summed across rows is at least 2∑w. Hence total row slack is at most
```
 3B−2∑w = (2D−3s+o(1))h.
```
Each row costs at most 3 by the older clipped-log calculation. No row has four positive weights for sufficiently large X. If t denotes the number of rows with three positive weights, then the total positive-price incidence count is at most 2B+t and at least 2(m−(a+o(1))h)−B. Thus t≥(3s−2a−o(1))h.

## A quantitative penalty on triple rows

Fix 0≤v≤v_0<u. A triple row has slack at least v/u except possibly if its actual singleton prime is in [bT e^(−v), bT e^v]. Indeed, three positive unclipped weights sum to at most 2. If the singleton is absent or below that interval its credit is at most 1−v/u. If its prime is above that interval its own weight had to be clipped down by at least v/u, reducing the row sum to at most 2−v/u. Either event gives the promised slack. **Each singleton belongs to exactly one row**, so at most (2b sinh v+o(1))h rows can be exceptions, by the prime number theorem. The error is uniform for v in a fixed compact interval by taking a finite mesh and using monotonicity.

Integrate this count of triple rows having slack ≥v/u. The total slack is at least
```
 (h/u) · [v_0(3s−2a)−2b(cosh(v_0)−1)−o(1)].
```
One may retain the positive part inside the integral, but the displayed expression is sufficient. Comparing the two estimates,
```
 s ≤ [2D + (2a v_0+2b(cosh(v_0)−1))/u]/[3(1+v_0/u)] + o(1).
```
Take u=2 and v_0=7/25; the exact expression is below 0.53649. This argument needs no numerical optimization, no conjecture on prime spacings, and no bound on how many rows may reuse an ordinary non-singleton factor. Counting the *prime* at the charged role rather than its repetitions is essential.

Historical transfers: [cooperative tournament swaps](https://github.com/eliottcassidy2000/math/commit/bfd5de60c36de2195de66b58a7e42aece72f4973) distinguish a named role from a generic occurrence; [the Golay price regions](https://github.com/eliottcassidy2000/math/commit/17682f06f64d0392168768bee52f32213acaba0e) suggest counting how many rows can attain a best-case charge; [the two-scale inverse modulus](https://github.com/eliottcassidy2000/math/commit/34e8fb7c33fcc0403456a30ab82efd756626f0a1) suggests integrating the slack within the cubic transition rather than charging all triples one fixed amount.
