# A regular language for the two highest Gilbreath reset choices

This strengthens [top-only Fermat rail](https://github.com/eliottcassidy2000/math/blob/b89f2d716ac9724100114a019500e7e29ade3f49/research/ramanujan-gilbreath-top-reset-pascal-fermat-rail.md) and the [mixed-choice slack transfer](https://github.com/eliottcassidy2000/math/blob/323c745f85295c4246d05111042bf3d74f791ba4/research/gilbreath-upper-reset-append-pascal-slack-dynamics.md). Start at the authentic prefix (2,3). At each step choose U=S+1 or L=S−1, where S is the sum of the right edge; require a strictly larger endpoint and retain a **complete** reset interval after each append. Both choices give the new wall height 1 even when the completeness requirement is dropped.

**Exact language.** The nonempty finite legal words are U, UU, UUU, …, or
```
U L^a (UL)^b U^c,  a≥1, b,c≥0.
```
There are exactly 1+floor(t²/4) legal words of length t≥1. Strict growth only excludes the initial L: it would repeat 3, while every later edge on a legal path has positive even-driver sum (upper adds positive mass; lower passes existing mass out toward the far end).

Let ε_t=1 for L and 0 for U, and use wall-outward slack with indices from zero. Its update is d'_i=Σ_{j<i}d_j+ε(1−i). At row i=2 this equals ε_(t−1)+ε_(t−2)−ε_t. At i=3 it equals 2ε_(t−2)+ε_(t−3)−2ε_t when those four choices exist. Therefore UUL and LULL are forbidden, already at rows 2 and 3. If two upper choices occur then there can be no later lower; after the first gap between lower choices, another pair of consecutive lowers would produce LULL. This forces the indicated form. Conversely, following initial U by a lowers gives exactly a ones followed by a zero as slack. If d≥0 with d_0=1, appending UL yields P²d+(1−i), where P is exclusive prefix sum. For i≥2 the contribution from d_0 is i−1 and cancels the negative term. The new d_0 is 1. All final upper choices preserve nonnegativity. Counting a+2b+c=t−1 gives floor(t²/4) triples in addition to the all-upper word.

**Exact arithmetic.** Write b_s=1 for upper and 0 for lower. The endpoint after t steps, whether or not completeness was retained, is
```
p_t=3+2 Σ_{s=1}^t b_s binom(t,s).
```
Indeed the divided even edge updates by x'=b_s·1+Px, with (P^k 1)_i=binom(i,k). Its sum just before step t is Σ_{s<t} b_s binom(t−1,s−1). The new gap equals twice this sum plus 2b_t. The binomial identity yields the formula.

Every infinite complete rail is eventually constant upper, constant lower, or alternating. The binomial formula on each regime is an integer-valued polynomial in t plus respectively 2^(t+1), zero, or 2^t. A finite sequence of binomial terms is periodic modulo any odd prime r with period r^a once r^a exceeds all the lower indices (Lucas). An exponential power term has period dividing r−1. Along each residue class of that combined period, divisibility modulo r repeats. Thus any prime divisor of any sufficiently late endpoint divides infinitely many larger endpoints. In fact each arithmetic progression of indices has infinitely many prime divisors among its endpoints: if finitely many odd primes supplied them, choose one fixed endpoint and enforce its exact valuations at all those primes by working modulo r^(v+1), increasing the Lucas period to r^(a+v) (Vandermonde and v_r binom(r^(a+v),j)≥v+1 for 1≤j<r^a). Every term on the resulting index subprogression would then equal the fixed endpoint, contradicting strict growth.

The prime-only branch from (2,3) is even shorter. At each split the two possible endpoints are successive entries in the following pairs:
```
(U,L):   (5,3), (9,7), (11,9), (21,19), (35,33).
```
The unique maximal increasing prime tape is **2,3,5,7,11,19**, after which both options are composite. It already skipped 13 and 17. This exact obstruction prices the two highest reset choices, not all resetting endpoints and not the Gilbreath conjecture.
