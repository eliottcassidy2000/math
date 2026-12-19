# Proper divisor staircases, Zeckendorf read packs, and the 2–4–8 sandwich

19 December 2026. Start from the [weighted zero-wall dictionary](https://github.com/eliottcassidy2000/math/blob/4bd0396b9b3c9eb07bbc711f48dbb6f6ca3f75c3/research/fermat-floor-sum-hyperoctahedral-zero-walls-and-divisor-balance.md), the [five-word Zeckendorf cube](https://github.com/eliottcassidy2000/math/blob/8038a74e4e85f31fdb57dfd71ae78df2f31290d7/05-knowledge/results/tournament_cube_zeckendorf_ferrers_packing_20261209.md) and the [marked 2,4,8 sandwich](https://github.com/eliottcassidy2000/math/blob/8038a74e4e85f31fdb57dfd71ae78df2f31290d7/05-knowledge/results/twin_sandwich_18_dyadic_and_42_common_return_20261209.md).

## The exact rank after removing the residue zero

For m≥2 and positive a,b, the full board is B_(i,j)=[m | i^a j^b], including the zero residue. For each given prime-power slot p^e write s_e=1+ceil(e/max(a,b)) and put R=product s_e. Let δ_a be 1 if a=1 or m is squarefree, and 0 otherwise; similarly δ_b. Then the board with the physical row and column of residue zero removed has, over every field, rank

    R − δ_a − δ_b,

and its nonzero Smith factors are all 1.

Proof. Locally, valuations give a nested staircase. If a≥b, the thresholds ceil((e−ai)/b), clamped below at zero, strictly decrease until hitting zero. This gives s_e distinct rows. The distinct columns change at exactly the row steps; deleting duplicates and reversing columns produces the square zeta matrix of a chain, Z_(i,j)=[j≤i]. Swap axes when b>a. CRT gives the zeta matrix of the product of those chains. Duplicate rows or columns split off by integral differencing, so all pivots in the compressed model are units.

The zero row is the all-one row at the top of that product poset. It disappears after removing residue 0 only if its type has no nonzero representative, i.e. the local all-one row requires valuation e in every slot. This is exactly δ_a=1. The all-one minimum column obeys the analogous δ_b rule. If just one is removed, delete its matching index on the other side to exhibit a full unit-triangular minor. If both are removed, the bottom row and top column in the remaining board become zero: their only 1 was at the removed endpoint. What remains is the zeta matrix on the proper poset. In every case this exhibits a unit minor of full rank. The formula was independently checked by binary Gaussian elimination for all 1,764 triples 2≤m≤50, 1≤a,b≤6.

For a=b=1 this recovers F=τ(m)−2. Keeping squarefree and prime-atom rows then preserves their distinct independent rank marks, not their physical cell weights. For p³ and min(a,b)≥2 it gives ranks 3 at (2,2) and 2 at max(a,b)≥3. At p²qr the same range gives 8. These are evaluation statements for the given exponent profiles, not a method for recovering them from an unknown modulus.

## A literal Zeckendorf packing on the unit staircase

Turn the full compressed board into a read model: x_j is an arbitrary quantity at each named product-chain address, and Y_i=sum_(j≤i) x_j is one raw read. The inverse on a chain is x_j=Y_j−Y_(j−1) for j>0. There is no universally valid way to recover x_j with just one of these two reads: the full Y-array is arbitrary, since the zeta is invertible.

Now require independent decoders to use disjoint raw reads. The interfaces j are a path, and choosing j uses the consecutive rows j−1,j. Thus an admissible selection is **exactly a binary word with no adjacent ones**. For l interfaces, the number of k-decoder packs is binom(l−k+1,k), and the total is Fibonacci F_(l+2). At three interfaces the five words are literally 000,100,010,001,101, the same legal words as the archived Zeckendorf/Ferrers comparator. This is an equality of marked selection problems, not an identification of numerical Fibonacci values with modular residues. Allowing reuse of raw reads removes the exclusion.

The tensor version has a sharp packing bound. For an address positive in each of s chain coordinates, the mixed difference uses exactly the 2^s raw readings in the unit block ending at that address. Two such blocks are disjoint iff some address coordinate differs by at least two. If the s chain lengths are L_1,...,L_s, the maximum number of independent full-block decoders is product floor(L_j/2). The upper bound groups the admissible endpoint indices into consecutive pairs on every axis; each Cartesian group contributes at most one. Taking every other endpoint on each axis attains it. These are exact read budgets in the named no-reuse model.

## What 2,4,8 can and cannot see

With modulus 2^e and a=b=1 the full chain lengths are e+1. Thus the three central dyadic boards are lengths 2,3,4; their no-reuse jump packs number 2,3,5. Their proper-board ranks are instead 0,1,2. Neither list tells whether the center is bracketed by primes.

Indeed both flanks m−1,m+1 are units mod m, so every fixed power of either gives the same all-zero row on proper columns in the central board. This is an exact blindness statement even if every exponent is read. Reading the endpoint in its **own** board gives a different mark: at center 8, the 7-side has no proper zero cell and the 9-side has exactly the four cells {3,6}×{3,6}. At center 4, the separate 3- and 5-boards are both empty. At center 2 one flank is the unit 1, not a prime. The outward dyadic continuation has a separate minimal ternary mark: for m=2^e u, the divisible-by-three flank is determined by (−1)^e u mod 3, and both avoid 3 iff u=0 mod 3 (an endpoint equal to 3 is the small exception). No finite window of binary digits of u determines this, because each congruence class modulo a power of 2 runs through all three classes modulo 3. Passing that outside mark is necessary for later twin candidates, not sufficient.
