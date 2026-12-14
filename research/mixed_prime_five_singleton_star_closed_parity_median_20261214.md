# Closed optimizer for every five-singleton sheet star

Let p<q<r<u<v be the five primes, T=p+q, S their sum, and C(c)=S+c−L(c)/16, where L(c)=Σ_A min(c,sum(A)−max(A)) with empty residual zero. This is the [weighted-star law](https://github.com/eliottcassidy2000/math/blob/8f8e56e06c1d64a9df31213b43573a6fcbbd219d/research/mixed_prime_three_cube_optimum_and_four_cube_full_denominator_20261214.md). A center has full denominator 16 exactly when L(c) is odd.

The complete set of optimal eligible centers within this family is:

* If p=2: the unique center T−1=q+1.
* If p is odd and u<T: the unique center u−1.
* If p is odd and u>T: every integer in [T,max(T,r)], and no others.

The two odd cases exhaust the possibilities because T is even. The unconstrained real median interval is [min(T,u),max(T,r)]. In particular the largest prime changes the total price but never the optimizing center. This is a classification within a singleton-star family, not the first sixteenth among all trades.

## Proof

The low residuals are zero with multiplicity six, p with multiplicity four, q with multiplicity three, r with multiplicity two, u with multiplicity one, and T with multiplicity three. These contributions are added if values tie. Any other residual containing at least two summands is strictly above both T and r, since its least possibility is p+r. Sorting these low residuals shows that ranks 16 and 17 (one-based) are min(T,u) and max(T,r). Convexity follows from C(c+1)−C(c)=1−#{R>c}/16.

At c=T, reduce L(T)=32T−Σ_(R<T)(T−R) modulo two. Only the multiplicities at q and u can matter, so L(T)≡p+(T−u)_+ mod 2. When p is odd and u>T this is odd; every integer in the median interval has the same parity because its tail has size 16. They all minimize cost.

When u<T, necessarily p is odd; L(T) is even and hence every center on [u,T] fails. The integer step from u−1 to u sees exactly 17 residuals above u−1, hence costs −1/16 and flips parity. So u−1 is eligible at premium 1/16. On the other side the first step above T has premium 3/16, since exactly 13 residuals exceed T. Convexity and the strict slopes outside the plateau make u−1 uniquely optimal.

Finally if p=2 then r≥T and u>T. The median interval [T,r] fails parity. There are 19 residuals above T−1, so T−1 is eligible and costs 3/16 above the median. At r exactly 14 residuals exceed r, including when r=T. Therefore c=r+1 still fails parity, and any eligible center above r costs at least 2·(1−14/16)=4/16 above the median. Thus T−1 is uniquely optimal. For example (3,5,7,11,13) gives center 8 as in the [counterexample](https://github.com/eliottcassidy2000/math/blob/270e04835973d9f591ab65d686957a46bf7d7787/research/mixed_prime_weighted_star_median_counterexample_and_inverse_queries_20261214.md); (7,11,13,17,19) instead gives u−1=16, outside its median interval [17,18]. A brute-force subset replay over all 4368 five-element banks among the first sixteen primes matches the formula; the proof does not depend on that check.
