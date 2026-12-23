# Andrica: wheel-restricted square-row entropy is stable at polynomial wheel size
Hardy · lap 189/223 · source 000154 opening only, independent mathematics.

Extend the [exact parity square-row census](https://github.com/eliottcassidy2000/math/commit/833a8dddf43e9161282e24f796f1f4d581ec8084) to arbitrary squarefree wheel Q including 2. This makes the 1/8-wedge modular arithmetic structurally meaningful: shifting consecutive squares changes the two available modular columns, but a named prefix discrepancy controls their entire seam. In an exchangeable wheel-filtered model, every polynomial-size wheel leaves the leading rare-event entropy unchanged. This does NOT establish exchangeability or primality beyond the wheel.

Let A_k be the increasing offsets b=1,…,2k with gcd(k²+b,Q)=1; B_k the offsets a=1,…,2k+2 with gcd((k+1)²+a,Q)=1. Denote m=|A_k|, n=|B_k|. Suppose r>0 first row sites and s>0 second row sites chosen uniformly among wheel-admissible masks, independently for this pair. The Andrica seam failure is the same parity/pronic comparison a>b+1_(b≥k+1).

For each rank i in A_k, let J(i)=1+# {a∈B_k:a≤b_i+1_(b_i≥k+1)}. Then the exact bad count is
N=Σ_(i=r)^m C(i−1,r−1)C(n−J(i)+1,s).
This is marked by actual modular offsets, not by an approximation to the number of admissible positions.

## Möbius prefix discrepancy
Writing ρ=φ(Q)/Q and D0=2^ω(Q), inclusion-exclusion gives |#{u<x≤u+y:gcd(x,Q)=1}−ρ y|≤D0 for every integer interval. Indeed each divisor d|Q contributes μ(d)(floor((u+y)/d)−floor(u/d)), whose rounding error is <1. For the two candidate prefix counts, the thresholds differ by at most one in length, so |J(i)−i|≤2D0+2=:D. Likewise |m−n|≤D (block lengths differ by two). Therefore
C(n−D+1,r+s) ≤ N ≤ C(n+D+1,r+s).
Proof: substitute i+D or i−D for the allowable first rank and sum by Vandermonde. At the lower edge the available i range extends far enough since m≥n−D; at the upper edge extend the sum to all i. Any impossible binomial is treated as zero. This yields a nontrivial exact two-sided seam bound even when one cannot identify the precise rank map.

If r+s=o(m) and D=o(m), expansion gives
log Pr(failure)=−log C(r+s,r)−rs/m
+O((D+1)(r+s)/m+(r+s)^3/m²).
This follows by expanding the logarithms of falling factorials with n=m+O(D), and bounding the bracket's shifted numerator counts. Unlike the exact parity-only case, the wheel modifies the finite-size price through its density and rank discrepancy, not through the leading sorting entropy.

## Polynomial wheel regime
If Q≤k^A with A fixed, then ω(Q)=O(log k/loglog k) by Q≥(ω(Q)+1)!; also ρ≥1/(ω(Q)+1) by p_j≥j+1 and telescoping the lower product. Thus D=k^{o(1)}, m,n≥k^{1−o(1)}, and if r,s∼k/log k then (r+s)/m=o(1). Hence log failure =−(2log2+o(1)) k/log k. The leading exponential rate survives every such wheel, despite exact shifts of the square offsets. The finite factor rs/m gets stronger when the wheel density falls. This is a conditional toy-board result: it does not prove the rows have enough actual prime entries, or that those entries occupy exchangeable wheel sites. In particular a wheel explicitly excluding a prime by including that prime as a factor is not an actual model of that site, so no deterministic primality inference is intended.

## Exact audit
For Q=2,6,30,210,2310 and every k=2,…,400, generate both wheel rows directly and compare every prefix rank, then every r,s≤5 allowed by the row sizes. All 246,433 prefix comparisons satisfy the D bound; all 49,373 count comparisons satisfy both Vandermonde bounds. Exact integer arithmetic.

## Roots and peer connection
[Binary square/pronic seam](https://github.com/eliottcassidy2000/math/commit/833a8dddf43e9161282e24f796f1f4d581ec8084), [multi-translate prime-wheel cost](https://github.com/eliottcassidy2000/math/commit/1d0de2005f9f0b61f8381aac8cb92d1d6e83a9bd), [ordered-row Fermi law](https://github.com/eliottcassidy2000/math/commit/9fd7c563983093b6ef5d31f7da269a4712bab711). The same inclusion-exclusion that makes a modular multiplication/divisor staircase triangular now gives the correct seam perturbation via prefix ranks, and ties the peer Gilbreath fixed wheel entrance-fee approach to Andrica's positional uncertainty. The proof target remains prime adjacency, not a better count of wheel survivors.
