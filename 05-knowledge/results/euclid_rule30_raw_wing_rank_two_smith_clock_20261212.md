# Raw right-wing blocks move the Rule 30 Smith chart by rank two

The [two-wing signed-area reduction](https://github.com/eliottcassidy2000/math/commit/7c55f3d7bdd194facfa2ddd306128b979ac61f2c) has a contrasting deterministic consequence. Take the first m available right-rim doubling bits as the anchor depths. Take *consecutive* physical right vertices after the anchors, starting at any fixed time. Fix the even remainder r of the sample size modulo P=2^m. On sizes n=Pℓ+r, the reduced m by m Smith chart is exactly
```
C(ℓ,r)=C(0,r)+ℓ(e_1 ∧ u_r)
```
over the integers, where e_1 marks the first period-jump anchor and u_r is fixed by the starting time and phase. Thus all but the first row and column are frozen across full blocks. This does not assert periodicity or small rank of the full growing tournament; it concerns the residual Smith chart after removing its unit factors.

## Proof

Write x_j(t) for the sign at jump anchor j at relative time t, and take z_j(t)=(−1)^t x_j(t). The first sign has exact period two, so z_1 is constant. For j≥2 the sign has period 2^j and flips on translation by 2^(j−1); the parity factor is unchanged by that translation. Thus z_j also flips under the half-period and sums to zero over a period.

For i<j with i≥2, split a length-2^j block into halves. The i-coordinate repeats and the j-coordinate negates, so their internal areas cancel. The i-coordinate sums to zero in each half; consequently the cross-area of the two half-blocks is zero. Several whole 2^j blocks still have zero area in (i,j) because both coordinate sums over each block vanish. It follows that a full P-block has horizontal sum S in the line Re_1 and area E in e_1∧Z^m. Its ℓ-fold repetition has sum ℓS and area ℓE, since S∧S=0. The remaining r-step prefix of the block has sum s_r and area c_r, so total area is c_r+ℓ(E+S∧s_r). Apply the integral elimination at even n. This also proves the result for any starting phase. Swapping the sign convention on all coordinates, or moving the alternating parity factor by one, leaves the area unchanged.

## Exact consequences for p-adic readout

Every principal Pfaffian of the reduced matrix is affine in ℓ because each monomial uses anchor 1 at most once. In particular for even m, write the full Pfaffian as a+bℓ: an odd prime not dividing b has exactly one exceptional block class modulo p^h in which the full Pfaffian vanishes modulo p^h. If b vanishes or is divisible by p, the ordinary one-variable linear congruence gives the exact alternative. There is no equidistribution assertion across the full space of matrices.

More generally fix a prime p and a size 2k of principal Pfaffian. Its ideal over Z_p determines the sum of the first k paired Smith exponents (alternating congruence preserves the Pfaffian ideal; evaluate it in paired normal form). The family of generators forms a vector v+ℓw. If w≠0, use a minimum-valuation slope coordinate and clear the other slopes by integral row operations on the vector of generators. The result is one affine generator plus fixed constants. The resulting valuation is either constant, or a+min(v_p(ℓ−c),D) for a single c in Z_p and a truncation depth D (possibly infinite). Thus on a fixed graph phase each cumulative paired Smith valuation has at most one p-adic center; individual exponents are differences of such readings.

## Replay

The first seven doubling depths, indexing the right rim at zero, are 1,3,4,6,7,9,15. For a start aligned at time 0 modulo 128, with sign +1 on a live cell and alternating factor +1 at the first column, one full block has horizontal sum (−128,0,0,0,0,0,0), and its area row at anchor 1 is (0,0,256,−512,1024,0,−768). All entries disjoint from anchor 1 vanish. The row is already nonzero over every odd prime because 256 is a power of two; the raw full-block chart moves, but on an affine line rather than in the Haar ensemble.
