# All-odd prime residue words: every lag is individually sharp, but the lags do not glue

Start from the [exact odd-strip Newton family](https://github.com/eliottcassidy2000/math/blob/8bd74a8f52c4f63eeeaf41761a2732dc5d445add/research/gilbreath_odd_run_pascal_residue_rigidity_20261214.md), [joint weight/adjacent-switch extremizers](https://github.com/eliottcassidy2000/math/blob/7825cd06fc699756572246e7f7e0b291b000aa42/research/gilbreath_odd_run_joint_minority_switch_extremizers_20261214.md), and [curried Pascal horizons](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) (keep the dyadic period when testing shifts). Normalize interior gaps by two. A depth-(r−1) all-odd strip forces an index word b with Δ^r b=1 over F2. Put P=2^s, the first power of two greater than r; all addresses are cyclic modulo P. Write w=P/2^popcount(r) for the minority weight minimum, d_h for the Hamming distance from lag h, and C_h for the number of ordered occupied pairs of displacement h in the support of the specified minority. At weight w, d_h=2w−2C_h.

## Each lag separately

Let Q=2^j be the exact power of two dividing 0<h<P. Then
```
min d_h = P/2^popcount(r-Q),
```
and the bound is achieved by some word of weight w (even though the choice may depend on h). One proof: S^h+1=Δ^Q times a unit with value 1 at Δ=0, so the output is in the order-(r-Q) Newton family. At pure lag Q the canonical word binom(i,r) gives binom(i,r-Q), reaching both minima. Multiplication of all addresses by the odd unit h/Q permutes the Newton family and preserves weight, so rotates this construction to lag h. To see invariance, an odd address multiplier replaces Δ by Δ times a unit evaluated as 1 on constants in the finite cyclic algebra. In fact the entire lag image is the order-(r-Q) family, with exactly 2^Q preimages per target (kernel dimension Q in the order-r affine space).

## All lags simultaneously: an exact shell invariant

For any weight-w word, the minority support is the triangular graph over the free address bits (those absent from r). For two distinct support positions the 2-adic valuation of their difference is the lowest differing free bit: all lower free bits agree, and all lower occupied bits are functions of those. Thus an occupied bit j of r gives C_h=0 throughout its shell, and that shell already attains its pointwise minimum.

For a free j, let F_>j and R_>j count, respectively, the free and occupied bits strictly above j. Starting at each occupied address, changing free bit j while keeping all lower bits has exactly 2^F_>j possible destinations. Therefore every weight-w word has the same total correlation on each shell:
```
sum_(v2(h)=j) C_h = w 2^F_>j,
average_(v2(h)=j) C_h = w/2^R_>j.
```
The averages also describe expectation at each fixed lag under a uniform minimum-weight word, by the odd-unit symmetry of that shell.

Let k be the next occupied bit above a free j. If every lag in shell j attained its individual minimum, the required average C_h would instead be w(1−2^(-(k−j))). Equating this to the actual average gives 2^(R_>j)(2^(k−j)−1)=2^(k−j). This holds iff k−j=1 and R_>j=1. Thus all lags can simultaneously attain their minima exactly at orders **P−1 or (P−1)−P/4** (the latter when P≥4). In those cases *every* weight-minimum word works. More locally, all lags in a free shell attain equality iff that bit is immediately below the top bit. The total excess Hamming distance in any other shell is fixed for every minimum-weight word:
```
(P/2^(j+1)) · 2w · (1−2^(-(k−j))−2^(-R_>j)).
```
These are exact constraints on coexistence of lag extrema, not randomness estimates.

## Orders 26, 27, 127

At order 27, all 64 minority pairs minimize adjacent switches. But their distance is ±4 or ±12 mod 32. Exactly 32 words minimize the lag-4 discrepancy and the other 32 minimize lag 12; none does both. The shell mean discrepancy is 3 while the pointwise minimum is 2. At order 26, among the 1,024 weight-minimizers, there are 64 adjacent-switch extremizers, 256 lag-4 extremizers, and no word simultaneously minimal at all lags. At order 127 the unique free-coordinate choice per minority support is a singleton at any marked position, so all nonzero lags have discrepancy 2 and are simultaneous minima. This explains why the same single-lag numbers are not interchangeable across 27 and 127.

An exact graph replay over all 512, 1,024, and 64 minimum supports at orders 25, 26, and 27 verifies the per-lag minima, shell totals, and disjoint 32/32 split. The classification above is for the index words forced by an all-odd strip, and does not establish that actual consecutive primes sustain one of those periods.
