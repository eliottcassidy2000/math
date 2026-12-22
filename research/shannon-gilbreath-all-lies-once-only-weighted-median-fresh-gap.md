# All fixed-lie asymptotic optimality with fresh interval boundaries

This completes the all-t once-only asymptotic companion to [the signed transition-potential lower bound](https://github.com/eliottcassidy2000/math/blob/bf3b3ff3ec0a0bb5786514b837b47e32c8182c91/research/shannon-gilbreath-binary-transition-potential-arbitrary-lies.md) and extends [the elementary one-lie fresh-boundary construction](https://github.com/eliottcassidy2000/math/blob/22117c0a9bc7d42af0d42d65f284d4ef27489671/research/shannon-gilbreath-once-only-single-high-fresh-boundary-endgame.md). It is a constructive discrete no-reread adaptation of the classical weighted comparison search of [Rivest et al. (1980)](https://people.csail.mit.edu/rivest/pubs/RMSKW80.pdf).

**Theorem.** Fix a nonnegative integer t. With at most t silent lies, the full-location adaptive cost for a single hidden site among K ordered slots, using only proper contiguous physical intervals and no physical interval twice, is
[
\log_2 K+t\log_2\log_2 K+O_t(1)
]
as K→∞. For a binary target word with 2r cyclic color transitions, even recovering only the bit has exact order
[
\log_2 r+t\log_2\log_2 r+O_t(1)
]
under the same once-only restriction, as r→∞. Unlike the one-lie proof, no two-contiguous-run invariant for the several lie-budget classes is needed. Exact finite capacities are a finer question. No claims at small K below the physical error-correction capacity.

## Weighted median with distinct early prefixes

An item x surviving the transcript has remaining lie budget e_x∈{0,...,t}. Give it weight
[
w_j(e_x)=\sum_{i=0}^{e_x}{j\choose i}
]
when j principal queries remain; eliminated slots have weight zero. Choose
[
m=\lceil\log_2 K+t\log_2\log_2 K\rceil
]
for sufficiently large K. The initial weight W_m=K w_m(t) satisfies W_m/2^m=O_t(1). Define D_j=max_{0≤s≤t} binom(j,s)=O_t((1+j)^t).

For any threshold comparison, the sum of the two successor total weights is the current weight (Pascal identity). As its prefix boundary moves across a surviving slot of remaining budget e, the yes-successor weight increases by binom(j−1,e) at a stage with j reads remaining. Thus an exact weighted median of the two hypothetical successor weights can be rounded to a physical boundary with imbalance at most D_(j−1) (the empty/full endpoints bracket the desired half). When choosing only a fresh proper physical prefix, select an unused boundary nearest this ideal; at most m earlier locations are blocked, and there are K−1 possible boundaries. This costs at most (m+2)D_(j−1) rather than D_(j−1) in the rounding error. No reread occurs. A query that is constant on all candidates is harmless or may be replaced by the nearest nonconstant fresh boundary when one exists; its weight bound is the same. Stop if the candidate set is a singleton.

Use this fresh-prefix strategy for
[
J=\lceil(t+2)\log_2 m\rceil
]
principal steps (J<m for large K). From
[
W_{j-1}\le W_j/2+(m+2)D_{j-1}
]
and the initial bound W_m=O_t(K m^t), after J steps
[
W_{m-J}\le O_t(K/m^2)+O_t(m^{t+1})=O_t(K/m^2).
]
Every live site has weight at least one. Their count is therefore O_t(K/m²). In the actual cyclic physical order there is an empty gap with Ω_t(m²) available boundary positions. This follows by summing the lengths of gaps between adjacent surviving sites. All future candidates are a subset of the current ones, so this gap remains empty for the entire rest of the computation.

## Fresh-boundary reserve and optimal late median

Choose that empty gap as the origin of a virtual comparison order on the surviving sites. As in the one-lie endgame, any nontrivial logical prefix can be realized by an actual circular interval whose starting boundary is any of the physical boundary positions in the empty gap, with end boundary fixed elsewhere. Use its linear representative (or its complement and invert the report). There are Ω_t(m²) distinct physical lifts of each virtual comparison, while only m+O_t(1) total queries will be made. Thus one can always choose an unused physical interval, including comparisons that would repeat as logical questions.

For the remaining m−J principal steps use the virtual weighted median with rounding error at most D_(j−1), independently of prior used intervals. If the ideal boundary is empty or full on the support and the support is nontrivial, choose the nearest nontrivial boundary, still within D_(j−1). No circular run regularity is needed.

Scale the recurrence by the remaining binary capacity:
[
\frac{W_{j-1}}{2^{j-1}}\le\frac{W_j}{2^j}+\frac{\mathrm{error}_j}{2^{j-1}}.
]
At the end of all m principal queries, the total extra contribution from the early fresh-prefix steps is bounded by
[
O_t(m^{t+1}2^{-(m-J)})=o(1),
]
because J=O_t(log m). The late rounding contribution is bounded by
[
\sum_{j=1}^m D_{j-1}2^{-(j-1)}=O_t(1).
]
Consequently W_0=O_t(1): only a bounded number of actual sites remain. Use ordinary binary search on these sites, repeating each **logical** comparison 2t+1 times and taking its majority. The empty gap supplies a fresh physical representative each time, so no physical interval is repeated and the majority is correct. This costs O_t(1) additional queries, even if all t errors had been postponed to this final stage.

## Matching bounds and interpretation

For full-location recovery the ordinary transcript-volume inequality K∑_{i=0}^t binom(m,i)≤2^m gives the matching logarithmic lower bound, hence the asymptotic result. For a binary target, compress complete same-color cyclic runs to sites. A query about neighboring run blocks lifts to one physical interval (with possible inversion on wrapping), and distinct virtual boundary pairs have distinct physical lifts. The full-location upper bound on 2r run sites is log₂r+t log₂ log₂r+O_t(1). The signed pair-transition potential proves the same order is necessary for even one bit on the original word, not just for run identification.

The main mechanism is that the early no-reread rounding penalty is polynomial in the query budget and is discounted by **the exponentially many remaining transcript branches**. By the time that penalty could matter, the actual eliminated physical addresses provide a superlinear fresh-boundary reserve. A mere coarse cyclic quotient without these addresses would lose the mechanism.

This result does not assert the exact Pelc capacity at arbitrary t or m, does not impose a maximum physical interval width, and gives no automatic actual-prime realization or Gilbreath leading-wall theorem.
