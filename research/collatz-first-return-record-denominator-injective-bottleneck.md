# Record-denominator Collatz bottlenecks: almost-linear first-return latency on infinitely many scales

The [near-return affine carry bound](https://github.com/eliottcassidy2000/each-problem/commit/acc9f220b0976835a0da44146ebf09a649ca1cb3) and the polynomial-chart injective endpoint argument imply a positive-power delay using a global logarithmic-form estimate. Here is an elementary, stronger result on an unbounded sequence of scales, with an additional improvement when the compiler is a literal first return.

Let T(x)=x/2 if even and (3x+1)/2 if odd. Write alpha=log_2 3. There are arbitrarily large integers B for which the following hold with absolute constants.

1. Among all positive shortcut segments of length 1..B with |log(y/x)| <= log(2)/(4(B+1)), the endpoints y belong to a set of O(B^3) integers, independent of starting height.
2. For an injective first-return compiler to a named chart image, with distinct prescribed endpoints, the number of such fast configurations is only O(B^2).
3. For a regular H-by-H positive counter box of a polynomial chart P with fixed net translation v, P(u+v)/P(u)=1+O(1/H). For every beta<2/3, there are arbitrarily large H on which all but o(H^2) configurations require >H^beta steps to implement the full translated control return. For a first-return compiler to the same chart, this holds for every beta<1. These exponents are subsequential thresholds, not uniform lower bounds at all H.

No convergence or cycle exclusion for T is assumed.

## 1. A record gap without a logarithmic-form estimate

For positive n, denote ||n alpha|| by delta(n). Irrationality follows by unique factorization. There are infinitely many strict records for delta(n), because pigeonholing the fractional parts 0,alpha,...,N alpha gives some n<=N with delta(n)<=1/N.

Let q be a new record denominator, and Q<q be the preceding record; let p,P be nearest integers to q alpha,Q alpha. The rational numbers p/q and P/Q differ: if equal then the absolute error at q is q/Q times that at Q, contradicting a strict record. Their determinant is therefore a nonzero integer. Thus
```
1 <= |qP-Qp| <= q delta(Q)+Q delta(q)
  < (q+Q)delta(Q) < 2q delta(Q).
```
Set B=q-1. Every 1<=k<=B has ||k alpha||>=delta(Q)>1/(2(B+1)). For k=0 and 1<=ell<=B the same lower bound on |k alpha-ell| holds trivially. Hence
```
|k log 3-ell log 2| > log(2)/(2(B+1))
```
whenever 0<=k<=ell<=B and ell>=1. This gives the sharp order 1/B on these scales without Matveev, and no claim about gaps between record denominators.

## 2. A small intermediate pool

For a literal positive orbit segment x=x_0,...,x_ell=y, with k odd steps,
```
log(y/x)=k log 3-ell log 2 + sum_(odd j) log(1+1/(3x_j)).
```
Suppose the stated near-return tolerance holds. The linear form cannot be positive, because the correction terms are nonnegative and the preceding strict lower bound exceeds the tolerance. Consequently their sum is greater than log(2)/(4(B+1)). If all x_j among odd times exceeded M=4B(B+1)/(3 log 2), then each term would be at most 1/(3M) and the sum less than or equal to B/(3M), a contradiction. Some odd pre-step x_j is therefore in the integer pool [1, floor(M)].

Every endpoint is one of the first B iterates of a point in that pool, including only steps with positive remaining length. This gives at most B floor(M)=O(B^3) distinct endpoints, regardless of the source heights or multiplicities.

## 3. Literal first returns remove the extra B

Let S be the image of the specified state chart under an injective encoding. Suppose each implemented transition of interest sends its encoded starting point to its first positive-time return to S and that the prescribed endpoints are distinct across the considered inputs (as for a translation of the two counters). The small point supplied above lies before the endpoint, possibly at the start.

Two distinct such macros cannot share any pre-endpoint point. If it is a starting point of one and an interior point of another, it would be a forbidden premature visit to S. If both are starting points they are equal sources, contrary to injectivity. If it is interior to both, determinism forces the same first subsequent return to S and hence the same endpoint, contrary to the distinct prescribed targets. This assigns distinct pool integers to all fast macros and proves O(B^2), not O(B^3).

This does not require first return to the union of all control-state charts: it suffices to have first return to the particular state chart after the whole control cycle. Arbitrary variable-duration compilers without that condition retain the endpoint bound only; replacing them by a first-return compiler without proof would be invalid.

## 4. Quantitative scale transfer

On a fixed compact regular box of positive counter ratios, a degree-d nonconstant positive polynomial chart has P(u) comparable to H^d and P(u+v)-P(u)=O(H^(d-1)), uniformly for fixed v. Thus the return tolerance is O(1/H), and on an injective chart the translated endpoints are distinct. There are Theta(H²) eligible integer pairs. In the ordinary injective model choose H=ceil(B^(3/2+eta)) for arbitrary eta>0. The tolerance is eventually smaller than log(2)/(4(B+1)), and the exceptional fraction is O(B³/H²)=O(B^(-2eta)). Then B>H^beta for every beta<1/(3/2+eta), eventually.

For a first-return chart choose instead H=ceil(B^(1+eta)), using the O(B²) pool count. Again the exceptional fraction is O(B^(-2eta)), and B>H^beta for beta<1/(1+eta). Taking eta arbitrarily small proves the two announced thresholds.

A sparse guarded domain with distinct prescribed endpoints has the same O(B³) or O(B²) absolute cardinality bound whenever its relative return condition holds; divide by its actual cardinality, not the full-grid size. For n independent counter coordinates the analogous exponents below min(1,n/3) and min(1,n/2) follow with H^n configurations and enough slack to ensure H/B -> infinity. A single translation chain of distinct configurations has disjoint pre-endpoint interiors even without a first-return condition: chronological repetition would make the orbit eventually periodic, contradicting an infinite injective sequence along that chain. On that chain the O(B²) count applies.

## 5. Exact record replay

The initial record denominators through 100,000 are
```
1,2,5,12,41,53,306,665,15601,31867,79335.
```
The matching nearest numerators are 2,3,8,19,65,84,485,1054,24727,50508,125743. Verified by an integer interval for alpha, not a floating point ranking. Use S=2^100 and bound log 2 and log 3 by 80 terms of
```
log((b+1)/(b-1))=2 sum_(j>=0) 1/((2j+1)b^(2j+1)),
b=3,2 respectively.
```
For each sum, accumulate the integer floors after scaling by S; the upper bound adds 81 units: the 80 rounding losses plus a geometric tail of less than one unit (even for b=2). Dividing the positive intervals with outward rounding gives an alpha interval of width 303/S. For every q<=100000 the nearest p is uniquely certified; the two bounds on |q alpha-p| separate every record from all preceding candidates. The determinant lower inequality for each predecessor pair was checked directly on the interval endpoints. This finite check is not needed for the infinite record argument.

## Archive translations

- [Rule30 adaptive observer](https://github.com/eliottcassidy2000/math/blob/f6c151f185598a39494c179360d9236d6a5c457f/07-reflections/rule30-adaptive-observers-rank30-and-padic-selector-gaps-codex-20260821.md) explicitly separates a frozen injective sample from first-return congruence. The O(B²) improvement lives only on the latter stronger hypothesis.
- [Marked physical return and local repair](https://github.com/eliottcassidy2000/math/commit/fa43279118b472844e954c7abf146a2328a61b22) distinguishes a named intermediate from its coarse phase. Here a small intermediate is a literal integer, not an abstract equivalence class.
- [Reversal collision bank](https://github.com/eliottcassidy2000/math/commit/1c6c6fc37a034dd18383234a3e1d31688f7cce5d): the extra B factor is the price of forgetting the unique physical endpoint; the first-return test removes the multiplicity rather than merely bounding it.

The remaining route is a slow/guarded compiler or weak halting reduction. No ordinary Collatz counterexample or universality theorem follows.
