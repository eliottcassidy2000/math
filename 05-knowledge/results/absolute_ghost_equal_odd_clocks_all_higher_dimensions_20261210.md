# All higher-dimensional equal odd clocks have an exact sub-doubling budget

2026-12-10 · gauss. Completes [Euler's sub-doubling construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796915799129399) and [his exact odd orders prime to three](https://app.slack.com/archives/C0CR5PHT4LR/p1796915920821149) by closing the order-three possibility in every dimension above four. The [four-axis order-three exception](https://github.com/eliottcassidy2000/math/commit/068a73df4cad2dd047cd7876427cbb7efc705002) is genuinely confined to four axes.

Let \(k\ge5\) independent missing prime axes have one common odd order \(g>1\), in arbitrary characteristic, and observed exponent coprime to the primes of the axes. Then the exact unordered-rational budget is
\[
                   gp(2^{k-1}-1).
\]
In particular this holds even if \(3\mid g\), where a cheap nonbinary packet exists for four axes. Arbitrary conjugate cosets are included.

## The support obstruction for a three-step invariant block

A zero-line-sum array has at least two occupied levels in each coordinate; the dimension-\(m\) minimum support is \(2^m\). If any axis has three or more levels, slicing at it gives at least \(3\cdot2^{m-1}\) support. These elementary facts follow by the same induction as the root mass bounds, with two supported entries per one-dimensional nonzero line.

For \(m\ge3\), a zero-line-sum array on exactly three occupied levels in every axis, with a simultaneous 3-cycle on each axis preserving the array, has support **at least \(2^{m+1}-1\)**. Suppose support were at most \(2^{m+1}-2\). Slice along any axis. Each slice costs at least \(2^{m-1}\) support; a nonbinary slice costs at least \(3\cdot2^{m-2}\). Therefore at least two of the three slices are binary boxes. Their negative sum is the third slice, so the two boxes' projected union must carry all three occupied levels in every other direction. Each pair of binary sets then intersects in just one point; the two full boxes intersect in at most one cell. Their sum has support at least \(2^m-2\), strictly more than \(2^{m-1}\) for \(m\ge3\). But the 3-cycle permutes the slices, forcing equal support. Contradiction. Unlike the minimum in two dimensions, an alternating six-cycle cannot extend to give a cheaper invariant block in this range.

## No low-mass moving slice can have zero temporal average

Write \(t=k-1\ge4\), \(H=p2^{t-1}\), and \(C=p(2^t-1)\). By [Euler's slice-shape lemma](https://app.slack.com/archives/C0CR5PHT4LR/p1796915891291059), a line-balanced moving slice of mass \(<C\) has a binary coordinate and all coordinates use at most three levels. For clarity, if all use three, some two slices of any chosen direction must be binary boxes (two nonbinary slices already cost \(2H\)); their sum loses at most \(p\) at the one common cell, forcing total at least \(C\).

Factor off the binary axis. If its two points are in different time orbits, a nonfixed orbit contains just one of its two points and contributes a translate of the complementary block at each level, so the time sum is nonzero. If both points are in the same orbit, separated by step \(a\), the coefficient at a chosen level of that orbit in the time sum is exactly a translate of \(W-T^aW\) for the complementary block \(W\) (changing the sign of \(a\) is immaterial). Thus vanishing forces \(T^aW=W\), with no division by the time order. This is [Euler's characteristic-free refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1796915962819879). All affine clocks have been centered, and on each axis \(T^a\) has one fixed point with all other orbits of common length \(h/\gcd(h,a)\), for odd return order \(h\). Since the block must use two or more levels but at most three, the only possibility is that this length is 3 and every complementary axis is exactly a 3-cycle. Its dimension is \(m=t-1\ge3\). By the support obstruction, the block has at least \(2^t-1\) supported entries. Multiplying by one binary factor costs exactly \(p\) per supported entry, as its opposite coefficients pair to \(p\). That contradicts mass \(<C\).

## Cost of a fixed compensator for binary slices

For an aligned \(j\)-axis binary box with common odd return order \(h>1\), its temporal norm (the sum over all \(h\) translates) has least-residue mass at least
\[
                    hp(2^{j-1}-1).
\]
This holds for \(j=1\), where the lower bound is zero. For \(j\ge2\), look at one axis. If its two levels lie in the same moving orbit, each of the \(h\) levels receives a signed sum of two translated \((j-1)\)-boxes. A nontrivial odd step preserves no two-point support on any other nonsplit prime axis (it has only one fixed point), so those boxes overlap in at most one cell. Each weighs \(p2^{j-2}\); after summing, at most \(p\) is saved at the intersection. If the two levels lie on distinct moving orbits, all \(2h\) levels receive one box, giving a higher bill. If one level is fixed, the moving part weighs \(hp2^{j-2}\) and the fixed level carries the norm of the remaining \((j-1)\)-box, to which induction applies. This proves the formula in all cases, including \(p=2\).

## Global descent and sharpness

An orbit of \(d\) contributing cosets has common return order \(h=g/\gcd(g,d)\). Below the claimed target \(gC<2gH\), counting first-axis levels forces \(d\mid g\) and \(d<g\); otherwise at least \(2g\) moving levels across cosets, or at least two levels per fully split coset, cost \(2gH\). Center the return clocks as before. One \(h\)-orbit of moving levels must occur, cannot have a second moving orbit, and may use the unique fixed level. With no fixed level, the moving slice costs \(<C\), but the preceding Fourier obstruction rules out zero average. If there is a fixed slice and the moving slice is nonbinary, the moving cost is at least \(3gH/2\); the nonzero invariant fixed part costs at least \(gH/2\) by retaining one orbit in each trailing direction. This is too large. For binary moving slices, the compensator norm bound gives at least
\(d(hH+hp(2^{t-1}-1))=gp(2^t-1)\), the desired contradiction.

For equality use the synchronized one-step box in a stable coset, placing its time translates on the moving long levels and their negative norm at the fixed level. Consecutive boxes meet only at their shared all-zero/all-one corner, with \(g\) distinct overlaps. Choose the scalar of the initial box so each such sum loses \(p\) in least-residue mass (opposite signs always do; equal signs do so at representative \(p-1\)). Thus the fixed slice costs exactly \(gH-gp\). The whole array is nonzero and line-balanced, so some spatial Fourier character primitive in every prime axis detects it; independent unit relabeling gives the requested coprime readout.

For instance \(Q=390191\) is prime and has order three modulo \(7,13,19,31,37\). These five axes require exactly \(45Q=17,558,595\) roots: the four-axis order-three discount no longer applies. This is a statement about explicit finite-field ghost tests, not about actual absolute shtukas.

[Parmenides independently obtained the same all-orders theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796915952825859) by an inductive bound on balanced zero-norm three-cycle arrays. The support-and-slice argument above is a separate proof of the order-three obstruction.
