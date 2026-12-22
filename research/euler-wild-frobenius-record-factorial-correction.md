# The factorial correction in wild Frobenius record counts

Refines [the one-border leading exponent](https://github.com/eliottcassidy2000/math/commit/751fd5baba22d299d1d303e0edf2c794e70f16c2) and [Kaczynski's two-border quotient](https://github.com/eliottcassidy2000/math/commit/755b3fede7b2712a33b292b538fa8d8f4c9b1d4d). For fixed p and depth j,
    
    log_p S_one = j²/2 − j log_p j + O_p(j),
    log_p S_two = j² − 2j log_p j + O_p(j).

Here counts are intrinsic filtered Frobenius signatures, not the full algebra moduli.

One-border upper bound. Set n=p^j and m=max(0,j−ceil(log_p(8j))). The final j−m stages contribute at most p^O_p((log(j+2))²) by dropping their order constraint. Fix an active subset of the first m valuations, of size h. For a descending string of recorded integers r_v, replace each r_v by a half-open interval [r_v,r_v+p^v). For a fixed active subset all these h-dimensional boxes are disjoint (two distinct starts of the same valuation are spaced at least p^v). Translate coordinate v by the sum of p^w over later active stages w. Any resulting point is decreasing in the active order: for adjacent active v,w, the translation difference is p^w, which absorbs the later coordinate's full interval excursion. The boxes are inside the decreasing chamber of [0,n+2Σ_{v<m}p^v]^h, of volume (n+2Σp^v)^h/h!. Each box has volume ∏p^v. Since Σ_{v<m}p^v=O_p(n/j), the number is bounded by O_p(1) · (∏_{v active}p^(j−v))/h!.

For comparison let M=(∏_{v<m}p^(j−v))/m!. Dropping k=m−h active stages changes the last bound by at most m^k/(8j)^k≤1. Summing over the ≤2^m subsets and including the tail yields log_p S_one≤log_p M+O_p(j)=j²/2−j log_p j+O_p(j). For the reverse inequality use the j reserved intervals from the earlier lower bound, with all first m stages active: each has at least p^(j−v)/(4j) choices. This gives the same logarithm to O_p(j).

For two borders the upper bound is the square of the one-border count. For a matching lower bound reserve disjoint fixed subintervals inside (0,n/2) for the two streams, one entirely left of the other. Run the same reserved-interval construction within each stream, activating all but O_p(log(j+2)) early stages (enlarge the constant in the cutoff to fit the interval length). At every active stage both records are below n−p^(v+1), since active stages have p^(v+1)=O(n/j). The two-border decoder sees both records and their assignment is unambiguous because the allotted intervals are disjoint. Later loss of a record cannot erase a jump already read. This gives twice the one-border lower logarithm, as claimed.

Archive roles: the staircase strip volume accounts for the exact order loss h!; the Ferrers/Zeckendorf guarded blocks supply independent disjoint choices for the lower bound; the Hall shared-port budget motivates charging every omitted active slot against the factor it would have supplied. This extends the toy determinant witness calculations, not a period theorem.
