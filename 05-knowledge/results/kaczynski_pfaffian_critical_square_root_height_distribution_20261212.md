# A critical square-root law for the least integral Pfaffian defect

Let E(p) be the least value of D=(x+z)^2+(y−1)^2 over integral triples with fixed signed Pfaffian p=1−xz+y. The [two-rail identity](./kaczynski_pfaffian_integral_height_two_rail_law_20261212.md) gives a distinct-integer count at heights much smaller than sqrt(p). At the critical scale, for any fixed real t≥0,
```
(1/P) # {1≤p≤P : E(p) ≤ t sqrt(p)} = F(t) + O_t(P^(-1/4)),
F(t) = integral_0^1 min(1, sqrt(max(0,t−4r)/r)) dr.
```
The value at r=0 can be defined by continuity on the right. Thus the limiting distribution has constant density arctan(1/2)/2 on 0<t<4, a strictly decreasing density on 4<t<5, and ends at 5:
```
F'(t) = [arcsin(2/sqrt(t)) − arcsin(2/sqrt(5))]/2,  4<t<5.
```
For example F(4)=2 arctan(1/2), so roughly 7.27 percent of large integer values still have E(p)>4 sqrt(p). The real optimum is identically zero for p≥2. The difference here is an integral height obstruction for the same marked frame, not a claim about a global arithmetic shtuka.

## 1. Tile the target axis by the two base rails

Interlace the bases j²+2 and j(j+1)+2. Omit the duplicate at j=0. They grow in alternating gaps j+O(1). In a cell between successive bases write B for the upper base, j for its index, and δ=B−p with 0≤δ<j+O(1). Uniformly in the cell, sqrt(p)=j+O(1) and the threshold is H=tj+O_t(1).

For this upper base, the exact reachable deficits δ are the integer intervals
```
|δ−n_k| ≤ sqrt(H−4 n_k−epsilon),   H≥4 n_k+epsilon,
```
where n_k=k² and epsilon=0 for the square rail, or n_k=k(k+1) and epsilon=1 for the pronic rail. This is just the previous formula for the two shift sets, reflected about the right endpoint of the cell.

Any lower base can reach at most O_t(sqrt(j)) integers into the current cell: to move above a base, the shift in the two-rail formula is at most sqrt(H). Any *farther upper* base can reach p only if δ+j≤ (t/4)j+O_t(sqrt(j)), since max(n_k+sqrt(H−4 n_k−epsilon))≤H/4+sqrt(H). For t<4 this is impossible for all sufficiently large j. For 4≤t≤5 such deficits lie within δ≤j/4+O_t(sqrt(j)), and the nearest upper base already covers them: its initial overlap interval reaches (t/5)j−O_t(sqrt(j)). For t>5 that overlap interval covers the entire cell for large j. Thus only the nearest upper base affects the limiting answer.

## 2. The overlap threshold equals one fifth

At k of order sqrt(j), interval radii are sqrt(tj−4 n_k−epsilon) and spacings are 2k+O(1). Spacings increase and radii decrease. As in the finite-cutoff proof, the adjacent intervals first cease overlapping when k=sqrt(tj/5)+O_t(1), so the first union interval reaches δ=tj/5+O_t(sqrt(j)). The endpoints are ordered (the drop in radius is at most the square root of four times the center spacing, smaller than that spacing except the initial indices); hence beyond the transition the intervals are disjoint. These statements also hold after rounding, with endpoint changes O(1) each.

Set r=δ/j. To leading order the overlap interval contributes min(1,t/5)j points. On its positive-length tail the disjoint intervals contribute
```
j integral_(t/5)^min(1,t/4) sqrt((t−4r)/r) dr + O_t(sqrt(j)).
```
Indeed summing twice the radii is a monotone Riemann sum with mesh 1/sqrt(j) in k/sqrt(j), then change variable r=(k/sqrt(j))². Rounding intervals and truncating them at the cell boundary each cost O_t(sqrt(j)); the odd centers k(k+1) are handled by replacing k with k+1/2. For t=0 the only reachable targets have square deficit zero and give O(sqrt(P)) points outright.

Sum the cell errors O_t(sqrt(j)) over j≤sqrt(P)+O(1) and both parities. The last incomplete cell has O(sqrt(P)) points. This gives the stated O_t(P^(3/4)) counting error. Differentiating the integral on 0<t<4 and 4<t<5 gives the densities above. In particular the square-root distribution has no atom and its compact support is not explained by a single norm estimate.

## Archive routes

[The exponent–dimension ledger](https://github.com/eliottcassidy2000/math/blob/395537b8edc50a89a42bb7742e61c20828620ab3/05-knowledge/results/chanpak_exponent_dimension_20261117/README.md) separates local control from a square-root projected count; [the Ramanujan/Pisano omitted address](https://github.com/eliottcassidy2000/math/blob/7efc619b77891ddf165195b3191bca40428bbffb/05-knowledge/results/ramanujan_omission_pisano_19_20261204/README.md) suggests keeping both base rails until the overlap is located; [Gauss's prime-power chart](./gauss_catalan_pfaffian_overlap_all_prime_3_5_7_20261212.md) supplies the signed defect without replacing it by a determinant alone.
