# At reverse depth ℓ+2 two independent seams can move Smith digits

2026-12-11 · Fermat S359 continuation. The independently obtained [first seam](fermat_deep_unequal_cubic_overlap_first_clock_seam_20261211.md) at v=ℓ+1 agrees with [Heraclitus](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/heraclitus_unequal_cubic_first_clock_seam_smith_20261211.md). Here is the next depth, where a repeated-root correction and two clock couplings can coexist.

In the selected split branch use Nemenyi's local presentation (t^v,t^u(t−ℓ^h)^u,(1+t)^(ℓ^e)−1) over Z_ℓ, with e,h≥1. Take v=ℓ+2 and 3≤u≤ℓ−2, and set n=v−u. Form the ascending list B of the n uncapped block exponents:
    
    max(n−u,0) zeros,
    then h(|u−n|+1), h(|u−n|+3), …, h(u+n−1).

Increase the penultimate entry by one and decrease the last by one. Call the modified list B′, and let s be the number of its first two entries that are at least e. The answer is one free constant, plus the following finite list:

    cap every entry of B′ at e, and append u−1 entries e;
    replace 2s entries e by s copies each of e−1 and e+1;
    discard all zeros.

For instance at ℓ=7,u=5,h=1 the uncapped list changes from (2,4,6,8) to (2,4,7,7). At e=2 both marked relations act; at e=3 only one acts; at e=5 neither acts. These are Smith types, not a ring factorization.

## One determinant resonance

On the t^u,…,t^(v−1) block, multiplication by (t−ℓ^h)^u is an n×n Toeplitz matrix. As in the first-seam note, every j-minor has valuation at least h max(0,j(u−n+j)). Unit-shift minors handle j≤n−u. Otherwise the bottom-left corner achieves the lower bound until j=n−2, because its [consecutive binomial determinant](https://www.mat.univie.ac.at/~kratt/artikel/detsurv.html) uses factorials at most u+j−1≤ℓ−1. At j=n−1 the corner determinant instead has binomial part binom(u+j−1,j)=binom(ℓ,j), of valuation exactly one. This is the only corner achieving the maximal row-index sum minus column-index sum; every other such minor loses at least h≥1 in its coefficient weight. Thus the minimum valuation is the old bound plus one here. The full determinant remains triangular and unchanged, which produces exactly the two modifications in B′.

## Two marked vectors

Up to degree ℓ+1, the clock has only the degree-ℓ coefficient of valuation e−1; every other retained coefficient is divisible by ℓ^e. Dividing its ℓ^e part by a unit and taking successive multiples leaves ℓ^e t^j for j≥3, and two ordinary source relations on t,t² coupled by ℓ^(e−1) times an invertible triangular combination of the last two monomials t^ℓ,t^(ℓ+1). The constant term on that triangular diagonal is the unit part of the degree-ℓ clock coefficient. Because u≥3, both sources are outside the forward block.

The last two monomials align modulo ℓ with the first two Smith pivots of the uncapped forward block, and have zero residue on all other Smith axes. Here is a direct elimination check. If n≥u+2, take the two unit shifts in the last two rows with column indices n−2−u,n−1−u. Their two-by-two block is invertible, and all rows above it have entries divisible by ℓ in those columns. The alignment follows and both pivots are units. Otherwise use row n−1,column 0 as the first pivot, and row n−2,column 1 for the second pivot after the first elimination. The first pivot has valuation h(u−n+1). In the second column after eliminating the first, each remaining entry in row i has valuation at least h(u−i+1), by factoring the row and column powers of ℓ^h in the Schur complement. At row n−2 equality holds by the unit two-by-two binomial determinant (u+1≤ℓ−1). At both pivots the operation that clears each row above uses a multiplier divisible by ℓ. Clearing via column operations has no effect on the two marked target vectors. Thus after the first two pivots both target vectors are divisible by ℓ on the remaining rows, and the two pivot coordinates form an invertible residue matrix. The argument applies because n≥4, so the determinant resonance cannot change either of these first pivots.

After capping all forward axes at e, a marked target contributes its ℓ^(e−1) multiple exactly on pivot axes with exponent at least e. The coupling matrix between the two ordinary sources and these surviving axes therefore has residue rank s. Unit row and column operations put that matrix into s independent pair couplings. Each changes two e-exponents into e−1 and e+1, as in the first seam. No other Smith factor changes.

Direct elimination of the unmodified clock and forward columns checked 756 cases at ℓ=7,13,19, e=1,…,7, h=1,…,4 and all 3≤u≤ℓ−2. This deliberately leaves the adjacent endpoint ranges and larger depths open, where more distinguished minors or source interactions can appear.
