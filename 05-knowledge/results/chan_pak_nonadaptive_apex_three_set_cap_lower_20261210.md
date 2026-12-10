# Nonadaptive apex banks need n/log n columns even without the all-pairs requirement

2026-12-10. Refine [Euler's nonadaptive all-pairs apex bank](https://app.slack.com/archives/C0CR5PHT4LR/p1796912988924009) and the [tree-aware numerical apex](https://github.com/eliottcassidy2000/math/commit/ec77330f7219fa0ecb3f4022f8e721737463cd5d). The observed base data are labeled cyclic triples and scores, plus numeric columns \(Ax\) for contact signs \(x\in\{\pm1\}^n\) chosen before knowing the tournament. No old Gram is assumed in the necessary bound.

**Theorem.** The minimum size of a bank that universally determines the labeled tournament from these data is \(\Theta(n/\log n)\). An upper bound is \((2+o(1))n/\log_2 n\), and the lower bound is at least
\[
 \left(\frac23\log_2(3/2.756)-o(1)\right)\frac n{\log_2 n}.
\]
The upper bound applies also if the old Gram is available. It does not require separating all pairs of disjoint subsets.

## Upper: separate triples, not pairs

For a hidden quotient the skew quotient kernel is exactly the span of the positive child-size vector. Thus a column fails there precisely when every child has the same mean contact sign. There are at least three children. It suffices that no three disjoint nonempty sets have equal mean in every column. The quotient's orthogonal child-constant projection then detects its sign, after subtracting already known quotient contributions.

Choose the signs independently and uniformly. Let \(a\le b\le c\) be the sizes of a fixed ordered triple of disjoint sets. Condition on the signs of the smallest set. The largest two sets independently must hit their prescribed sums. The binomial point-mass bound \(\min(1/2,C/\sqrt{s})\) for a sum of \(s\ge1\) signs gives a collision probability at most \(\min(1/2,C/\sqrt b)\min(1/2,C/\sqrt c)\) in one column.

Set \(L=n/(\log_2 n)^2\). If \(c\le L\), all three sets together have size at most \(3L\) and the total count of triples in this range is \(2^{o(n/\log n)}\), by the binomial bound for selecting their support and then three-coloring it. The per-column probability is at most \(1/4\). If \(b\le L<c\), there are at most \(2^{n+o(n/\log n)}\) triples (choose the largest set arbitrarily and the other two as small sets); the probability is \(O(\log n/\sqrt n)\). If \(b>L\), there are at most \(4^n\) triples, and the probability is \(O((\log n)^2/n)\). The union bound on independent columns tends to zero with \((2+\epsilon)n/\log_2 n\) columns for any fixed \(\epsilon>0\), and also with an \(\epsilon\) of order a sufficiently large constant times \(\log\log n/\log n\).

## Lower: cap sets from selector sums

A universal bank for these numeric observations must rule out equal mean signatures on **three disjoint equal-size sets**, even if it tolerates equal means on a pair. Otherwise make them the three children of an inflated cyclic triangle, with fixed arbitrary tournaments inside them, and place the other vertices as uniform exterior contacts to this module. Reverse just the quotient triangle. Both labeled tournaments have the same cyclic triples and scores; the differences of all \(Ax\) columns vanish because the three equally sized children have equal contact sums. This proves a necessary test for the weaker universal problem without the old Gram.

Partition \(3d\le n\) vertices into \(d=\lfloor n/3\rfloor\) disjoint triples. A selector chooses one vertex from each triple and is indexed by \(\mathbf F_3^d\). Partition the selectors by their integer signature vector of contact sums across the bank. A monochromatic nonconstant affine line would choose the same vertex in each constant coordinate and all three vertices in each moving coordinate. Subtract the common selections from all three signatures. The remaining selections would be three disjoint equal-size nonempty sets with equal sums, hence equal means. Every fiber is consequently a cap set. By [Ellenberg and Gijswijt](https://annals.math.princeton.edu/2017/185-1/p08), its size is at most \(O(2.756^d)\).

For a uniform selector, the entropy of its sum signature is therefore at least \(d\log_2(3/2.756)-O(1)\). Each coordinate of that signature is the sum of \(d\) independent bounded signs and has variance at most \(d\). A discrete integer variable of variance \(s^2\) has entropy at most \(\tfrac12\log_2(2\pi e(s^2+1/12))\), by adding independent uniform noise of width one and applying the Gaussian entropy maximum. Subadditivity over the contact columns gives the claimed lower bound. It is not a lower bound when an old Gram is part of the input, since that additional observation can distinguish some even-size child examples.

Archive draws: [exact one-apex inverse moves](https://github.com/eliottcassidy2000/math/commit/8859ca63) for separating fixed contacts from the observed orientation, [adaptive ternary color cuts](https://github.com/eliottcassidy2000/math/commit/20f41e74) for treating three children as a joint obstruction, and [third-order readout tests](https://github.com/eliottcassidy2000/math/commit/4dca0b3a) for replacing pairwise separation by the literal concurrent witness.
