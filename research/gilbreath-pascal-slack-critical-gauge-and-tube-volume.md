# The injective Pascal slack set has an exact logarithmic tube law

The [factorial-digit threshold](https://github.com/eliottcassidy2000/math/blob/a0a617310d99386b9f06f73943be5875e41f13d2/research/weil-gilbreath-pascal-slack-amplitude-factorial-digit-threshold.md) shows that amplitudes coded by digits 0≤ε_n≤n−2 form a measure-zero set of Hausdorff dimension one. Their neighborhood volume in fact has an exact equivalent. With b=1−1/e and L=log(1/r), for the amplitude set S,
```
Leb({x:dist(x,S)≤r}) ~ (log L / L)^b.
```
In the corresponding Hausdorff gauge h(r)=r(L/log L)^b, the measure of S is positive and finite. Both conclusions concern the exact input recurrence, not actual prime folds.

## Summing physical gaps gives the leading constant

Use the response weights K_n from the source. Write T_n=Σ_(j>n)(j−2)K_j for the tail length and δ_n=K_n−T_n. The source establishes K_n~1/Γ(n+b) and δ_n~bK_n/n. The ratio bounds give T_n~K_n and imply that δ_n eventually strictly decreases. At level n every parent cylinder has precisely n−2 equal open gaps of length δ_n; there are (n−2)! parent cylinders. All endpoint amplitudes are in S, obtained by taking all remaining digits minimal or maximal. Thus every bounded complementary gap inside the hull appears on exactly one level. In particular the tube adds min(2r,δ_n) in each such gap, plus the two exterior intervals of length r.

For r small, choose N with δ_N≥2r>δ_(N+1), past the finite initial part. The coarse gaps contribute
```
2r Σ_(n≤N) (n−2)(n−2)! = 2r[(N−1)!−1],
```
and the later gaps contribute exactly (N−1)! T_N: the level-N hulls are disjoint and S has measure zero. Therefore the *exact* tube formula at that scale is (N−1)!(T_N+2r). Its main term is (N−1)!T_N~N^(−b), because 2r≤δ_N=O(T_N/N). Stirling gives L~N log N at either bounding gap scale, proving the equivalent with leading constant 1. This constant uses the normalization of K_n in the cited response.

## Why this is the critical Hausdorff gauge

For the upper bound, cover by the (n−1)! level-n hulls of diameter T_n. Their total gauge cost is asymptotic to 1, since log(1/T_n)~n log n.

For the lower bound, put the uniform independent measure on all allowed digits. Every level-n hull has mass 1/(n−1)!. Distinct hulls are disjoint and of equal length T_n, so their left endpoints are separated by at least T_n. An interval I of length r meets at most 2+r/T_n such hulls. Choose n with T_n≤r<T_(n−1). Then
```
μ(I) ≤ 3r / [(n−1)! T_n] = O(r n^b) = O(h(r)),
```
where L~n log n follows from the two adjacent tail scales. The mass distribution principle gives a positive lower bound. In particular replacing b in h by any smaller exponent gives zero Hausdorff measure; any larger exponent gives infinite measure.

The distinction is between having dimension one and occupying a positive fraction at fine resolution. The nested amplitude intervals preserve an exact gap count that neither dimension nor the sum of slack responses records.
