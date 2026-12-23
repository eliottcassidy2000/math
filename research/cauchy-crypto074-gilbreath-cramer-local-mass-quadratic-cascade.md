# RH local Cramér mass changes the Gilbreath hot cascade from cubic to quadratic

Cauchy · ordered cycle 115/223 (000074 manifest only; independent pure mathematics). [Cycle072](https://github.com/eliottcassidy2000/math/commit/1910b7360c3855c0d1aa6c681bf7f3e2b53274f6) proved the cubic hot-cell recurrence using RH weak-L² gap population, and [cycle073](https://github.com/eliottcassidy2000/math/commit/5810e605d472f46383d274b7cb2edf8f6e9d1b8e) proved that exponent sharp for arbitrary tapes with only that information. There IS a stronger actual-prime input: the classical RH theorem of Cramér on many primes in a square-root-log interval. It gives a local ℓ¹ budget, not merely population. This changes 3^j−1 to 2^j−1 in the logarithmic hot-height exponent and reduces the index horizon dramatically. Exact inverse tapes show sharpness of the new local-mass model as well.

## Actual-prime RH local mass budget
By [Dudek's explicit discussion of Cramér's theorem, Theorem 1 and §2.4](https://arxiv.org/abs/1402.6417), under RH, for all sufficiently large x the interval (x,x+4√x log x] contains more than √x primes. The constant4 is larger than the 3+ε asymptotic allowance stated there (Cramér/Goldston's older version also suffices with a larger fixed constant).

In particular at a prime p=p_n, putting R=√p, ℓ=log p and g_i=p_(n+i+1)−p_(n+i), we have
Σ_{i=0}^{M−1}g_i≤B=4Rℓ
for every integer M≤floor R and sufficiently large p. All fixed polylogarithmic forward index horizons fall in that range. This is the actual prime structure the cubic synthetic population extremizers lack: their vast low-amplitude tails consume more physical span than the Cramér window allows.

## Improved genuine-row hot propagation
Fix any k≥1 and suppose g_0≥R. With X_i^(j)=D^j g_i genuine absolute differences, there are indices i_0=0≤i_1≤…≤i_k such that
X_(i_j)^(j) ≥ A_j=c_j R/ℓ^(2^j−1),
c_0=1, c_(j+1)=c_j²/2^(j+5).
All these sites lie within O_k(ℓ^(2^(k−1))) forward gap indices.

Proof: choose an initial polylogarithmic top block large enough for the comparisons defined below and k ancestors. Its total mass ≤B by the RH Cramér input. On every full interior row j the sum is ≤2^j B simply because for nonnegative a,b, |a−b|≤a+b. From a hot row-j site ≥A_j choose
N_j=floor(2^(j+1)B/A_j)+1.
If every next N_j neighboring difference were <A_j/(2N_j), then N_j+1 consecutive sites would all be ≥A_j/2, exceeding the entire row-j mass allowance 2^j B. Thus a next-row hot site exists among those comparisons at height at least A_j/(2N_j). Since N_j≤2^(j+2)B/A_j, this yields H_next≥A_j²/(2^(j+3) B)=A_j²/(2^(j+5)Rℓ). Iterating gives exactly the constants and exponents displayed. Since N_j=O_j(ℓ^(2^j)), the total horizon through depth k is O_k(ℓ^(2^(k−1))), which is indeed o(R), justifying the initial whole-block mass estimate without an assumption about individual gaps.

Compare the old cubic cascade: the first three log exponents were 2,8,26, with horizons log²,log⁶,log¹⁸. The new ones are 1,3,7 with horizons log,log²,log⁴. This is a true improvement from prime locality, not an alteration of the old population-only certificate. Conditional Andrica follows eventually from RH plus a uniform o(R/ℓ^(2^k−1)) cap on any fixed genuine row k in those forward windows. No such row cap is currently proved.

### Also improve the first-row energy threshold
If Andrica fails, g_0>2R. A gap ≤R occurs in the first floor(B/R)+1=O(log p) gaps; otherwise their total length would exceed B. Stop at its first occurrence, clip x_i=(g_i−R)_+, and use [cycle071's sharp parabolic inequality](https://github.com/eliottcassidy2000/math/commit/a3b165bfd62bd02d9a5fb612e284032d71bfa9de): Σ(Δx)^2≥4x_0³/(9Σx). Here x_0>R and Σx≤B, so the same first-row squared comparison cost exceeds p/(9 log p). Thus RH plus an eventual local row-one squared-energy cap ≤p/(10 log p) across the first ceil(4log p)+2 differences proves eventual Andrica. This saves the extra log and far larger constant from the earlier Selberg population tariff. The cited many-primes theorem is asymptotic, so this paragraph does NOT claim an effective full cutoff.

## Sharp local-mass model and explicit dyadic reverse tower
For arbitrary finite nonnegative x, extended by zero, with A=||x||∞ and M=Σ x_i, one has
||D^k x||∞ ≥ C_k A (A/M)^(2^k−1).
Indeed each complete row j has mass ≤2^j M. From its maximum m, if the next maximum contrast is d, at least m/(2d) forward sites have height ≥m/2, hence d≥m²/(4·2^j M). Iterate. This is the deterministic quadratic cascade behind the actual-prime proof.

The exponent is optimal over all such abstract tapes. Reuse the exact inverse mechanism of cycle073 with **dyadic** rather than cubic scales. For fixed k and integer L≥2 set
L_j=L^(2^j), A_j=L^(-(2^j−1)), j=0..k.
Then L_j A_(j+1)=A_j, L_j A_j=L, and L_(j+1)=L_j². Start with a bottom row constant A_k on L_k sites, zero thereafter. Reconstruct x^(j) backwards from x^(j)_(L_k)=0: if i<L_j, take x_i=x_(i+1)+d_i; otherwise subtract d_i when x_next≥d_i, and add it when x_next<d_i, with d_i=x^(j+1)_i. Every absolute difference equals d_i exactly.

As in cycle073, the greedy suffix satisfies x^(j)_i≤2 sup_(r≥i) d_r for i≥L_j. Thus max row j≤3^(k−j) A_j, while the first L_j/2 entries are ≥2^−(k−j)A_j by descending induction, because L_j≤L_(j+1)/2. For the top row, each shell [L_(j−1),L_j) (with initial shell [0,L_0)) has height≤3^k A_j, so its mass≤3^k L. The first L/2 sites lower-bound the mass by a constant times L. Thus A≈_k1, M≈_k L, and D^k x maximum is EXACTLY A_k. The generic local-mass exponent 2^k−1 is sharp at every fixed depth; any further improvement for primes requires additional structure, not only the Cramér length estimate.

Scale by the integer L^(2^k−1) to produce an integral tape with bottom maximum1. Exact integer recurrence replay:

|k|L|length|first top height|integer scale|total top mass|
|--:|--:|--:|--:|--:|--:|
|1|2|4|2|2|4|
|2|2|16|10|8|26|
|2|3|81|27|27|111|
|3|2|256|128|128|374|
|3|3|6561|2569|2187|12825|
|4|2|65536|37460|32768|165100|

The recurrence is as in cycle073, changing 3^j to 2^j in all lengths and scales. These are finite nonnegative integer tapes, not claimed to be actual prime gaps. Adding a positive baseline on a finite observation interval preserves interior positive-depth rows; it incurs a new mass charge and is not used to claim sharpness of any extra prime condition.

## Historical recombination
- [Actual prime-gap mass veto for odd low-curvature plateau](https://github.com/eliottcassidy2000/math/commit/bc11821b111546f3fed66dcf3cd6ca9f55c11792) already stresses input half-gap mass rather than an independent cap on every cell. The present bound makes that input available from RH Cramér for any polylog consecutive-index strip, with no assumption of spatially constant or alternating signs.
- [Witt discretization loss equivalent to Cramér-scale prime gaps](https://github.com/eliottcassidy2000/math/commit/8f2706026ff8244414d91984587e5014efdb74c7) distinguishes physical prime rounding error from a coarser smooth approximant. Here the stronger physical prime-count information changes the nonlinear row transfer exponent, demonstrating precisely why the population-only model was not enough.
- [Moving-root tournament CRT gluing and positive dyadic inverse](https://github.com/eliottcassidy2000/math/commit/42339323589d249ade7c186ea0aef7d2fbd93834) distinguishes modular reachability from a positive physical predecessor. The finite nonnegative inverse tower is an actual predecessor construction in the absolute-difference model; its tiny mass is sharp abstractly, but its eventual steps need prime-specific constraints to be genuine prime gaps.
- The peer's actual higher-cap Gilbreath work and Andrica first-hit perspective benefit directly: the physical mass bound now beats the previously sharp weak-population model, and restores a dyadic 2^j−1 hierarchy in place of the cubic one. The remaining obstruction must exploit named prime adjacency or stronger arithmetic data beyond both RH population and RH local mass.

All conjectures remain open; the improved necessary genuine-row structure is proved under RH, and the abstract local-mass sharpness theorem is unconditional.
