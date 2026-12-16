# Exact eventual optimal bit for two squared prime marks

Sample distinct integers p²q²uv up to X, with four distinct primes and p<q, u<v. Let ν_X be the distribution of its two squared primes and w(p,q)=(pq)^(-2)/Z, where Z=(P(2)^2−P(4))/2 and P is prime zeta. Let m(p,q) be the product of the two smallest primes different from p and q. By the [marked reciprocal-sum law](https://github.com/eliottcassidy2000/math/blob/4185dd89601974c491f18b5c3f4a2000325b10fa/research/multiple-repeated-primes-signed-reciprocal-mark-law.md), the two suppressed fixed pairs are {2,3} and {2,5}. This becomes an **exact sign partition at all sufficiently large X**, simultaneously for every prime pair:
- deficit at {2,3}, {2,5}, and every infeasible pair, i.e. (pq)^2 m(p,q)>X;
- surplus everywhere else.

Thus the exact TV observer is “is this one of the two small pairs, or is it infeasible?” The leading-order observer omitting infeasibility loses precisely w(infeasible). With Y=√(X/6),
```
w(infeasible) ~ log log Y/(Z Y log Y).
```
That cost is beyond every inverse-log order, but is larger than the corresponding single prime tail at the same cutoff by a log log factor, before normalization.

## Uniform sign

Set L=log X, y=X/(pq)^2, s=log y. Compare the marked count divided by y to the aggregate count divided by XZ. The latter equals (log L+M−R)/L+O(log L/L²), with M the prime Mertens constant and R the w-mean of 1/p+1/q (strictly greater than 9/14). For s≥L/2 the marked count divided by y is bounded below by
```
(log s+M−1/p−1/q)/s − O(log L/L²).
```
Indeed the squarefree semiprime main term is uniform there by the [Crișan–Erban expansion](https://people.maths.ox.ac.uk/~erban/papers/paperDCRE.pdf#page=6). For each excluded prime r among p,q with r≤L² subtract at most π(y/r)/y=1/(rs)+O(log L/L²) using the PNT expansion; otherwise use the trivial upper bound 1/r≤L^(-2). Counting any overlapping exclusion twice only lowers this bound. For every pair except the two small pairs, 1/p+1/q≤9/14. The main function decreases in s for large L, so comparison at s=L leaves a positive gap of at least (R−9/14)/L up to a smaller error. The two excluded fixed pairs have negative gaps by the known fixed-pair expansions.

For log y<L/2, the two deletion terms together are at most 2π(y)/y after normalization, uniformly regardless of where the marked primes lie. This is negligible relative to log log y/log y once y exceeds a sufficiently large fixed constant y_0. Choosing y_0 so the surviving proportion is at least (3/4)log log y/log y, monotonicity bounds it below by 1.5 log(L/2)/L, exceeding the reference. For feasible pairs with y≤y_0 there is at least one term, giving proportion ≥1/y_0. The remaining pairs are infeasible and truly have zero mass.

## Tail

A pair with neither 2 nor 3 marked has m(p,q)=6. Thus the infeasible tail differs from the condition pq>Y only on pairs containing 2 or 3 with pq of order Y, because 6≤m(p,q)≤35. Those finitely many small-mark tails contribute O(1/(Y log Y)) by the prime number theorem. For the unrestricted distinct semiprime product m=pq, the counting function has main term x log log x/log x. Partial summation with m^(-2) yields a tail asymptotic log log Y/(Y log Y): the integral term contributes twice that main equivalent and the subtracted boundary term contributes once. Divide by Z. This is a family of integers, not a result about actual prime-gap walk frequencies.
