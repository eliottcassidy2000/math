# Chord-palindrome gaps: finite moments across the critical exponent

Let Y_m be the positive adjacent Hamilton-score drop for a uniform adjacent pair of balanced half-words of length 2m beginning with 1, divided by 2^(2m). This extends the [limiting dyadic gap law](https://github.com/eliottcassidy2000/math/blob/2ac6ab099e7cd43b8d25805d81ce10b17eaafab7/research/weil-chord-palindrome-adjacent-gap-limit-and-dyadic-heavy-tail.md) and the [square-root cutoff for the tail](https://github.com/eliottcassidy2000/math/blob/96ea93a2bfb15133e60e6d321050149ae8e5e8c3/research/weil-chord-palindrome-gap-tail-square-root-gaussian-cutoff.md). The first moment is critical. Above it, a *macroscopic*, not square-root, carry controls the exponential rate.

* For 0<p<1, E[Y_m^p] converges to E[S(A,B)^p]/(p+1), with the independent geometric indices and scale S of the limiting gap law.
* At p=1 the previous exact mean asymptotic is sqrt(pi m)/2.
* For every fixed p>1, put x=2^p. Then
```
lim_(m→infinity) (E[Y_m^p])^(1/m) = x^2 / (4(x−1)).
```
The rate is attained by a carry run of a=(t+o(1))m ones, with t=(x−2)/(x−1), followed by no trailing zeros. This is a score-gap statistic, not a Chan–Pak coverage or arbitrary-pruning result.

## Uniform size bound from the carry formula

In the [affine carry law](https://github.com/eliottcassidy2000/math/blob/0957ebf16a6f92d330282a0883c37604a2a08eaa/research/chord-palindrome-pruning-binomial-rank-screen.md), a pivot suffix is 0 1^a 0^b with a>=1, b>=0, unchanged prefix length ell=2m−a−b−1, gap Kz+C+2d. Its K expression gives Kz/2^(2m)<=c·2^max(a,b) since z<2^(ell−1). The same bound applies to C: for the fixed prefix 10, there are 2^b+2^(a−1)−1 elementary increments, each costing O(2^(a+b)), by the elementary drop formula with stripped address at most 2^(a+b+1). Since a+b<=2m−2, this bounds C/2^(2m) by O(2^max(a,b)). Thus Y_m<=c·2^max(a,b) for an absolute c.

For the fractional-moment bound, conditional on the leading bit being 1, a prescribed collection of k other positions all of the same color has probability at most 2·2^(−k), by balanced sampling without replacement before conditioning. Removing the last lexicographic word multiplies bounds by at most 2 for m>=2. When max(a,b)>=k, either b>=k (the final k bits are zero) or a>=k and b<a. For each a in the latter case there are at most a possible b, and the run determines a specified set of a one positions. Therefore P(max(a,b)>=k)=O((k+1)2^(−k)), uniformly in m. Together with the size bound this gives uniform integrability of Y_m^p for p<1. The factor 1/(p+1) is the pth moment of the independent uniform variable in the known limiting law.

## Upper rate for p>1

An all-one or all-zero block of length j at any fixed suitable position has probability at most a constant times binom(2m−j,m)/binom(2m,m), by exchangeability before leading-bit conditioning. Union over O(m) positions, then sum over j. Using the uniform size bound gives an upper bound for E[Y_m^p] of a polynomial factor times
```
sum_(j=0)^m x^j binom(2m−j,m) / binom(2m,m).
```
Set l=m−j and extend the sum in l to infinity. The numerator is then at most x^m (1−1/x)^(−m−1), by the binomial series. The central denominator has mth-root 4. This yields the claimed upper exponential rate.

## Matching lower rate

Set b=0 and a=floor(tm). Keep the prefix beginning 11 and the prescribed terminal 0 1^a. The allowed words are counted by binom(2m−a−3,m−a−2). For the same carry type, a prefix starting 100 also exists for all large m: the required numbers of ones and zeros in the free prefix both grow linearly. Comparing the two stripped prefixes shows a difference of at least 2^(ell−3) in z. Since both gaps are positive and K(a,0) grows as a positive constant times 2^(2a), every chosen 11-prefix gap is at least c'·2^a after normalization, with c'>0 fixed. The bounded parity term has no effect on that inequality at large m.

The binomial count just used differs by only a constant factor (for fixed p>1) from binom(2m−a,m). At l=m−a=m/(x−1)+O(1), Stirling's formula gives the same exponential rate as the infinite binomial sum above. Equivalently the consecutive-term ratio of binom(m+l,m)x^(−l) crosses 1 at l=m/(x−1)+O(1); the exponential rate of that largest term is the rate of the sum. This proves the lower bound and the macroscopic witness. Near p=1 the rate is 1+O((p−1)^2), consistent with a mesoscopic cutoff at the critical moment.
