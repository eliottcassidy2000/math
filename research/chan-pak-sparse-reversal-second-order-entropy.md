# Second-order feedback-arc lower bound for typical Chan–Pak targets

[Gauss's sparse-reversal compression](https://github.com/eliottcassidy2000/math/blob/6f532e62ca4abca884e42a820a9ec90183d4cce0/research/gauss-chan-pak-sparse-reversal-compression-and-typical-lower-bound.md) bounds the retained vertices by 2k+floor(log₂ H) for a tournament of Hamilton count H and feedback-arc number at most k. The logarithmic bound on feedback arcs for almost all targets can be sharpened by treating the marked positions as genuine endpoints, none unused.

Let T=log X, l=log T, and
```
C* = 1−log 2−2 log(log 2) = 1.039878660… .
```
For every fixed C>C*, asymptotically almost every prime p≤X, and almost every integer up to X in the sense of exceptional density zero, has **no** realization with at most
```
floor( T / ( l + log l + C ) )
```
backward arcs. This includes odd targets; it does not show they have any realization at larger feedback number. The second-order log log log X term and the constant come from endpoint-occupied boards, not from a construction.

## Count endpoints and slack together

Write L=floor(log₂ X). For j backward edges let t=2j−s be the number of marked endpoints, so these labels have no isolated vertices. A graph on the t ordered marks admits exactly 2^j j! lists of directed endpoint slots (edge ordering and ordering within each edge). Every such list of 2j slots uses all t labels. An upper bound for the number of lists is
```
(2j)! · binom(2j−1,s),
```
since the positive multiplicities of the labels are compositions of 2j into t parts, and each multinomial count is at most (2j)!. This upper bound includes lists that do not give simple graphs, which is harmless. The remaining unmarked vertices have total at most L, so the profile count is at most binom(L+t,t), allowing both exterior gaps as a harmless overcount. The product relative to the all-endpoints bank is bounded by
```
binom(2j−1,s) (2j/(L+1))^s .
```
Summing s gives the bound for fixed j,
```
[(2j)!/(2^j j!)] · binom(L+2j,2j) · (1+2j/(L+1))^(2j−1).
```
The term (2j)!/(2^j j!) is the number of perfect matchings on the ordered marks when s=0; using arbitrary k-edge subsets here would cost an unnecessary factor about e^(2j). Each displayed factor is increasing in j for fixed L, so use the j=k bound times k, and add one for the empty board.

## Expand the count at the relevant scale

When k∼T/l and L∼T/log 2, Stirling and the bound above give
```
log #targets ≤ k [2 log T − log k + C*] + O(k²/L + log(k+1)).
```
Indeed the first factor contributes k log(2k)−k+O(1), and the binomial contributes 2k log(L/(2k))+2k+O(k²/L+log k). Integer rounding of L and summing the edge counts are absorbed by the error. For k=floor(T/(l+log l+C)), the bracket is l+log l+C*+o(1), while the error is o(k). Thus
```
#targets ≤ X · exp(−(C−C*+o(1)) T/l).
```
This is o(X/log X), so comparison with the prime number theorem yields the prime statement. The gain is a sharper necessary lower bound on descriptions of typical counts; it does not assert the constant or second-order term is best possible.
