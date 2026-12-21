# Erdős #367: a countable menu with a sharp fractional Pell threshold

[Euclid's Ahlfors-regular menu theorem](https://github.com/eliottcassidy2000/math/blob/adb13c2336c6c887f3aca0804d50273a865f67b2/research/euclid-erdos367-fractal-allocation-metric-threshold.md) interpolates the prescribed and continuum thresholds. The same intermediate powers can arise from **countable compact menus of Hausdorff dimension zero**, by a different mechanism: after finite tolerance, the tail becomes a single filled interval.

Fix β>0 and permit only δ in D_β={0}∪{h^(−β): h=1,2,…}. Put s=1/(1+β). Use the [marked calibration](https://github.com/eliottcassidy2000/math/blob/c694b8a1cad34f21318eec65b7acf93732ea8cee/research/heraclitus-erdos367-flexible-allocation-pell-threshold.md), with H_e=6·5^(e+1). Given G(e)>0 with G(e+1)/G(e)→1, let J_e=floor(H_e/(e^(1+s)G(e))). For almost every λ>0:
- if Σ 1/(eG(e)) converges, there are only finitely many depths with a hit for 1≤j≤J_e;
- if it diverges, infinitely many depths have hits in J_e≤j<2J_e, **using only δ=O(e^(s−1)) from the tail**.

For β=1 this gives denominator e^(3/2)G(e), although the menu is countable. At G=1, no fixed member of this same countable menu can supply infinitely many witnesses on the shortened scale, almost surely. This does not follow from the Ahlfors-regular result or from unioning fixed-allocation hit probabilities.

## The interval reservoir

On a compact interval of positive λ, write X=2^(j+1)λ+2log(T_e)/log(a) and C_e(λ)=(2/3)(1+λ)log(T_e)/log(a), with T_e=5^(e+1), a=2+√3. Then C_e(λ) lies between fixed positive multiples of e. An m in the allowed progression is a hit exactly when X−m lies within 1/8 of C_e(λ)D_β.

The mean-value theorem bounds each gap for h≥M by C_e(λ)β h^(−β−1). Choose M=ceil(C e^s) with a sufficiently large fixed C. The gaps are at most 1/8, therefore the width-1/4 neighborhoods of this whole tail overlap, connect to 0 and cover the interval [0,C_e(λ)M^(−β)]. The latter contains [0,c e^s] for a uniform c>0 because 1−sβ=s. All the allocations used there have size O(e^(s−1)). For an upper envelope split at M'=ceil(e^s). There are O(e^s) earlier entries, each contributing an interval of length 1/4; the later entries lie in one interval of length O(e^s). Uniformly this gives a cover of total strip width O(e^s).

For rigor in using that upper cover as λ varies, for each of the earlier entries solve the affine inequality in λ directly, using slope 2^(j+1)−(2/3)δ log(T_e)/log(a) ≍2^j once a hit is possible. The tail is covered by the single outer interval in X−m of width O(e^s), independent of λ. As before m≥5^e forces 2^j≫H_e. The measure of the union on a compact interval is O(e^s/H_e) at every possible j. First Borel–Cantelli proves convergence.

For divergence retain just the solid inner strips of X−m in [0,c e^s]. Their separation, widths and clipped-child bounds are exactly the interval case of the marked flexible-allocation proof, with e^s in place of e. Conditional on the earlier-stage dyadic partition, which has depth ≤2J_(e−1)+O(1), each trial has mass comparable to e^s/H_e. In an earlier retained strip the conditional probability of the k-event, k>j, is O(e^s/H_e+2^(j−k)); the boundary cost divides the finer strip width by the coarser strip width. Thus conditional second moment gives a hit probability ≫min(1,J_e e^s/H_e), and conditional misses multiply. This proves divergence.

For G=1 and any fixed δ the trial probability is O(1/H_e). Up to 2J_e the total over all valuation depths is then bounded by a constant times Σ e^(−1−s)<∞. Borel–Cantelli and a countable intersection exclude infinitely many witnesses per fixed menu member on this shorter scale. There is no paradox: the working tail assignments tend to zero without eventually equaling a single option. This is a statement about the marked calibration, not an upper bound or solution to #367.

## Exact mass of the crowded tail

The independent [CRT nonreturn argument](https://github.com/eliottcassidy2000/math/blob/f1c531dd35ff1339f7ea7b9d522c18bc0bf59cda/research/lagrange-erdos367-pell-menu-residue-nonreturn.md) now gives threshold orders for arbitrary menus. The concrete reciprocal-power family additionally permits an exact leading coefficient and fraction of the mass supplied by a vanishing tail.

Fix C>0 (the value of C_e at one λ) and let h_C be the first index such that C(h^(−β)−(h+1)^(−β))≤1/4. The gaps decrease strictly, so the first h_C−1 tolerance intervals are isolated and the remaining ones form a single interval attached to 0. Their total length is exactly h_C/4 + C h_C^(−β), including both endpoints of the tail interval. As C→∞, h_C~(4β C)^s. Consequently the full marked target width is asymptotic to (1+β)(4β)^(−βs) C^s, and the connected vanishing tail supplies the exact limiting fraction 1/(1+β)=s. For the reciprocal menu the total is asymptotic to √C and the crowded tail supplies one half, not merely an unspecified positive fraction. These are target-coordinate widths, before any phase averaging or claim about the distribution of actual Pell witnesses.
