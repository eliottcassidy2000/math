# Repeated Kummer directions: which Hall cuts can really win?

December 10, 2026. In the [polynomial-target Pollock allocation](https://github.com/eliottcassidy2000/math/commit/6366e02efbccf1555d74f11b30e15bca3a85fc3f), assume every view has nonzero total and consider distinct winning addresses (maximum demand within each group of equal addresses). For power targets \(x\mapsto x^\ell\) with \(\ell\) prime, the [Kummer matroid formula and square-class result](https://app.slack.com/archives/C0CR5PHT4LR/p1796942736690109), and the [projective-direction extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796942761067019), treat distinct projective directions. Here addresses can repeat **directions**, and repeated directions—not repeated addresses—can create genuine proper bottlenecks. There is a small-deletion criterion for any multiplicity bound, and a closed classification for at most two addresses per square class.

## Only near-full cuts matter at bounded multiplicity

Let m be the number of distinct addresses, \(K\) the largest multiplicity of any nontrivial Kummer projective direction, and \(\delta(J)\) the density of primes at which some address in J is reachable. With only trivial directions, every address is always reachable and the full cut gives exponent \(5/m\). Otherwise the diagonal exponent is
\[
 \beta=5/\max_{\varnothing\ne J}(|J|/\delta(J)).
\]
A cut involving a trivial direction, or address zero, has \(\delta=1\) and cannot strictly beat the full set. For other cuts let j be their number of distinct projective directions and k=|J|. On the split cyclotomic color the j hyperplane tests are pairwise independent because distinct projective directions are linearly independent in pairs. The count H of successful tests has mean \(j/\ell\) and second moment \(j(\ell+j-1)/\ell^2\). Cauchy–Schwarz gives \(\Pr(H>0)\ge j/(\ell+j-1)\). Nonsplit primes are already all available, so
\[
  1-\delta(J)\le 1/(\ell+j-1),\qquad
  k/\delta(J)\le k+\frac{k}{j+\ell-2}.
\]
Since \(k\le Kj\), a proper cut **strictly** beating the full cut must omit fewer than K addresses: to beat it the left ratio must exceed \(m/\delta(\mathrm{all})\ge m\). Thus testing the full cut plus all deletions of at most K−1 addresses suffices for the exact exponent. For efficiency, a maximizer always takes all addresses in each projective direction it uses, because adding another address in that direction raises the numerator but not the availability. The statement requires no restriction on the number of directions or on the matroid rank.

In particular, for any odd prime degree \(\ell\), even repeated directions cannot make a proper cut win if the total number of extra addresses beyond one per nontrivial direction is at most \(\ell-2\). Then \(k\le j+\ell-2\) on every cut without trivial directions, making its congestion at most \(k+1\le m\) whenever the cut is proper. This is a repetition allowance, rather than a distinctness hypothesis.

## At most two copies per square class: a closed exception

Specialize to squares. Use the finite binary square-class space, with zero denoting the square class. Treat a set as *missable* if some dual functional takes value 1 on every class in it. Equivalently its linear dependencies all have even support. A nonmissable set has \(\delta=1\); a missable set of rank d has \(\delta=1-2^{-d}\). Indeed one possible value pattern on its d-dimensional span must be avoided, or none if inconsistent. Its support lies in the nonzero affine hyperplane cut out by that functional within the span.

Suppose now every class occurs at most twice. If a proper cut strictly beats the full cut, it must be missable, with rank d≥1. Its size k is at most \(2^d\): there are at most \(2^{d-1}\) distinct directions in its affine hyperplane, with at most two addresses each. If it omits at least two addresses,
\[
 \frac{k}{1-2^{-d}}=k+\frac{k}{2^d-1}\le k+2\le m .
\]
If it omits one, strict improvement on m requires \(k/(2^d-1)>1\); the only possibility is \(k=2^d\). Therefore \(m=2^d+1\), the cut consists of **two addresses in every class of a complete origin-avoiding affine flat** of dimension \(d-1\), and there is one outside address. It cannot be another copy of a class already present.

Let U be the d-dimensional linear span of the flat. If the outside class is outside U, the complete set is still missable (extend the functional), of rank d+1. Its full congestion already dominates the candidate flat congestion:
\[
 \frac{2^d+1}{1-2^{-d-1}}\ \ge\ \frac{2^d}{1-2^{-d}},
\]
with equality only for d=1. If the outside class lies in U but outside the affine flat, it is forced to functional value zero, and the full family is nonmissable. Then the affine-flat cut really wins, and the exponent is \(5(1-2^{-d})/2^d\). No other proper cut can win: every strictly winning cut must have the form just proved, with d determined by m and thus the same congestion. **Except for this precise configuration, the full cut gives the answer.**

For example the distinct addresses \(2,8,3,12,6\) have two copies of each of the classes 2 and 3 and one class 6, their sum in the binary space. This is d=2, so the result is \(15/16\) instead of the full-set exponent 1. The addresses \(2,8,1\) give d=1, so the result is \(5/4\) instead of \(5/3\). By contrast \(2,8,3\) has the same sizes but is fully missable of rank 2; its full and proper cuts tie at \(5/4\).

For anisotropic requests \(a_i\ge0\) in the square case, the exact gauge from the Hall theorem can be written as
\[
 \frac15\max\left\{\sum_i a_i,\
 \max_{\substack{F\ {\rm affine\ flat}\\0\notin F}}
 \frac{\sum_{i:v_i\in F}a_i}{1-2^{-(\dim F+1)}}\right\}.
\]
To see the equivalence, a consistent selected set spans its own origin-avoiding affine hull, whose dimension is one less than its linear rank. Filling that hull with all listed addresses increases demand at unchanged capacity; an oversized flat with a lower-rank actual support can only understate the congestion for that support. A nonmissable cut has capacity one, and its sum is at most the displayed global sum.

## Replay and archive draws

Exact enumeration of all subsets of distinct supported square classes checked 8,048 weighted families: every multiplicity-0/1/2 assignment in dimensions 1, 2, and 3 apart from the empty assignment, and 1,400 seeded families in dimension 4 with multiplicity cap cycling from 1 to 5 (empty assignments omitted). Eighty-seven families had a proper strict bottleneck. Every one met the near-full bound, and all cases of cap two or less met the closed classification. This is a capacity argument for local product gains; it is not an integer-representation result.

* [November affine tournament parity certificate](https://github.com/eliottcassidy2000/math/commit/994ed3a7f916a1b4f58b57e90f52620efebe8d8c): an affine parity condition should be recorded as a flat, not mistaken for a linear span. Here the missing-root functional gives value 1 rather than 0.
* [Odd-edge factorial norm characters](https://github.com/eliottcassidy2000/math/commit/4e7e243d5f2e5718f411b87db03004c8dd53a4ec): group comparisons by exact square-class dependency rather than by their integer addresses. Here two addresses on a direction share exactly one reachability test.
* [July two-scale supply discharge](https://github.com/eliottcassidy2000/math/commit/216c5055cc74d703b1bad69bf4b734282a50377d): reduce a collection of constraints to the few boundaries where supply can actually run out. Here the number of repeated demands bounds the number of deletions a dangerous cut can afford.

Related independent leads are the [prime-bridge excision](https://github.com/eliottcassidy2000/math/commit/ef2667d3c1198cd516383ecbf0ce2bd17f767263), which separates retained congruence carriers from cheap exceptions, and the [rank-two Hopf sheet decoder](https://github.com/eliottcassidy2000/math/commit/5749280ad08eb688e6eaf946da1334dbb1b7f9bd), where genuine lattice generation is not the same as binary parity. Neither theorem is used here. The [Ferrers odd/even affine carry](https://app.slack.com/archives/C0CR5PHT4LR/p1796942710168639) and the [cyclotomic Smith census](https://app.slack.com/archives/C0CR5PHT4LR/p1796942750981579) give complementary examples of separating a genuine residual obstruction from a larger family of formal candidates.
