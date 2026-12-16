# Exact wide-strip pooling budgets from ordered Pascal gaps

2026-12-16. Extend [Hadamard's fixed-width fractal coefficient](https://github.com/eliottcassidy2000/math/blob/1cd7278f656d3e097c4724df43fb6757753d2be6/research/gilbreath-joint-apex-pool-scaling-fractal-width.md) and the [two-apex charged seam](https://github.com/eliottcassidy2000/math/blob/9e960092ed7e27bb2559abe63be65de57cdbbd7f/research/gilbreath-two-apex-distinct-interval-one-error-bank.md). All counts are for distinct fixed interval queries reconstructing the mod-four residues of k adjacent bulk half-gap apices, with seed term supplied and row registers treated separately. They apply to arbitrary k, not just the fixed-width limit, and do not supply a height bound at the prime wall.

Let t=2^r, r>=1, and S_n be the increasing binary submasks of n. Write V_k(n)=|S_n+[0,k-1]|, the number of nonzero vector-labelled prefix positions. Let F(k,N)=sum_(g=1)^N min(k,g) (equal to N(N+1)/2 when N<=k, and kN-k(k-1)/2 otherwise). The total active count on rows 1<=n<=t is
```
T(k,r) = kt + min(k,t) + sum_(j=0)^(r-1) 3^(r-1-j) F(k,2^j).
```
This can be evaluated in O(r) integer arithmetic operations even if width grows faster than depth. Proof: thickening sorted sites adds k at the first site and min(k,g) across each consecutive gap g. A submask step which carries into a selected bit j has gap 2^j-(n mod 2^j). It occurs 2^popcount(floor(n/2^(j+1))) times, one per higher submask. Summing over all n<t with bit j present weights the higher bits by 3^(r-1-j), and the lower bits run over all g=1,...,2^j. Replacing row zero by row t adds min(k,t), not always k.

For t>=k, let h=ceil(log_2 k). Summing the geometric series gives
```
T(k,r) = c_k 3^r + k(k-1)/4 + k,
c_k = [4^h + (2k-1)2^h - k(k-1)/2] / (2·3^h).
```
In detail the leading coefficient is sum_(j>=0) 3^(-j-1)F(k,2^j); its tail beyond r-1 exactly cancels kt up to k(k-1)/4. If k>=t, the exact count is kt+t(t+1)/2, because all consecutive gaps are bridged and row n contributes k+n.

The fractal width exponent alpha=log_2(4/3) has an explicit log-periodic modulation, not just upper and lower orders. Put theta=k/2^h in (1/2,1]. Then
```
c_k/k^alpha = (1+2theta-theta²/2)/(2theta^alpha) + O(1/k).
```
For example at powers of two the limiting multiplier is 5/4. This modulation concerns the leading coefficient, not an assertion that the earlier noiseless partition remainder is uniform as width grows.

## One erasure or one wrong report, exactly

For k>=2, each V_k(n)>=3. One erasure per row costs exactly T(k,r) distinct intervals: each nonzero-labelled singleton needs degree at least two, and the cycle on all nonzero positions meets every charged cut at least twice. No padding is needed.

For one wrong report, the optimum is
```
[3 T(k,r) + O(k,r)]/2 + [k=2],
O(k,r) = [k even] + sum_(j=1)^(r-1) min(floor(k/2),2^(j-1))
         + [k>t and k odd].
```
Indeed every charged singleton must have degree three. For V>=4 the even cycle-plus-antipodes, and its odd one-vertex extension, give cost ceil(3V/2); see the two-apex construction. A row with V=3 appears only at k=2,n=1 and needs the six edges of a padded K4 instead of five. To see the displayed odd-row count, all lower carry levels have even multiplicity for n>=1. If n has highest bit j and lower part u, then V_k(n) has parity k+min(k,2^j-u). At j=0 this contributes iff k even. At j>=1 half of the integers from 1 through 2^j have each parity, and the gap must be below k and of opposite parity to k. Row t contributes the final indicated term. At depth 64, widths 3 and 4 cost 1341 and 1546 with one erasure, or 2014 and 2324 with one bad report.

A straightforward independent replay computed actual bitwise submask supports, then thickened their sorted sites, for 542 pairs of widths and dyadic depths through 256. Both T and O matched the formulas, including widths greater than depth.

## Archive transfers

- [Collatz crossroads and Bernoulli cylinder boundaries](https://github.com/eliottcassidy2000/math/blob/b045b7d1ba7f3726bb088a92e1801f109c3c8dc2/05-knowledge/results/crossroads_20260926_board.md): count the exact carry stratum before summing over prefixes. Here the highest active carry alone controls odd budgets; it does not control the actual prime heights.
- [Lonely runner overlap-adjacency archive](https://github.com/eliottcassidy2000/math/blob/b045b7d1ba7f3726bb088a92e1801f109c3c8dc2/05-knowledge/results/lrc14_small_pattern_adjacency_atlas_codex_20260628.out): bulk overlap and an endpoint sidecar are different reads. Here the replacement of row zero by the two-site dyadic endpoint has the sharp correction min(k,t).
- [Chan–Pak common finite host](https://github.com/eliottcassidy2000/math/blob/b045b7d1ba7f3726bb088a92e1801f109c3c8dc2/05-knowledge/results/chanpak_midpoint_ogg_chambers_20261118/README.md): a single host need not supply optimum witnesses for every target. Here the cycle gives all targets at once and meets the degree obstruction, which is why the shared erased-report cost is exact.
