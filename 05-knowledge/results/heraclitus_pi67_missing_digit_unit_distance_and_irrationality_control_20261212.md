# A decimal-tail Hadwiger–Nelson test and an exponent-two control

**The requested statement about π is not proved here.** It is equivalent to saying that no sufficiently late tail of π is restricted to the two digits 6 and 7. The results below give an exact geometry of that digit restriction and show why even perfect information about the irrationality exponent is not enough by itself. They extend the archive's [marked staircase unit-distance comparison](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/heraclitus_staircase_border_cylinder_and_consecutive_power_cutoff_20261212.md): equal digital or combinatorial addresses do not by themselves supply geometric contacts.

## 1. An exact unit-distance graph on the two-digit square

Let D_b be the set of numbers in [0,1] with a base-b expansion using only 0 and b−1, including both endpoints. For every integer b≥8 the only unit-distance pairs in D_b × D_b are
```
(0,y) ~ (1,y),    (x,0) ~ (x,1).
```
Thus the induced Euclidean unit-distance graph is exactly a 4-cycle on the four corners, a disjoint family of edges along opposite boundaries, and isolated points in the interior. It is bipartite and chromatic number two. This is a thin-subset statement, not an upper or lower bound for the full plane.

**Proof.** The first-digit pieces are [0,1/b] and [1−1/b,1] intersected with D_b. If neither coordinate crosses the pieces, the squared distance is at most 2/b². If both cross, it is at least 2(1−2/b)²>1. So exactly one coordinate crosses; call its absolute difference u, and write v for the other absolute difference. Let s=1−u. Reflection x↦1−x preserves D_b, so s belongs to D_b+D_b, and 0≤s≤2/b.

If v=0, unit distance forces s=0 and gives exactly the horizontal or vertical endpoint pair asserted. Otherwise let k≥2 be the first differing digit in the v-coordinate. Truncating the digit difference gives
```
(b−2)b^(−k) ≤ v ≤ b·b^(−k).
```
If s>0, its earliest nonzero summand digit at place ℓ puts it in [(b−1)b^(−ℓ), 2b·b^(−ℓ)]; this estimate is made before any addition carries. Hence either s≤2b·b^(−2k) (also including s=0), or s≥b(b−1)b^(−2k). There is no third possibility. Since the squared-distance defect is v²−2s+s², the two cases give respectively
```
distance²−1 ≥ [(b−2)²−4b] b^(−2k) > 0;
distance²−1 ≤ [b²−2(b−1)²] b^(−2k) < 0.
```
For the second bound use 2s−s²≥(2−2/b)s. At base 10 the forbidden window in squared distance is therefore the open interval (1−62·10^(−2k), 1+24·10^(−2k)) when the other coordinate first differs at digit k. The weakness of a plain parity coloring is that it would allow all cross-face contacts; the exact digital scales rule out every oblique unit contact.

**Translation to π.** For x with decimal digits only 6 and 7, the map x↦9x−6 sends that tail set onto D_10. If π had an eventual 6/7-only tail, every z_n=9{10^nπ}−6 after some index would lie in D_10. Any crossing in the above forbidden window, with the transverse difference on the stated digit scale, among pairs of points formed from these tails would exclude that hypothesis. No infinitely-late such witnesses are known here. Exact nontrivial unit contacts on genuine π-tail differences would instead force a quadratic equation for π, so any useful test in this form has to use a window, not aim for exact equality.

### Sharp scale-free tolerance (follow-up)

A [parallel calculation at base 10](https://github.com/eliottcassidy2000/math/blob/dfad4c139593cf43771074a2ba601403540a06eb/research/pi_67_digit_tail_quantitative_unit_distance_exclusion.md) gives the positive bound 6/25 times the smaller squared leg. The best possible universal constant at every b≥8 is actually
```
|u²+v²−1| ≥ c_b min(u²,v²),   c_b = 1−4b/(b−2)².
```
In particular **c_10=3/8**. In the one-cross case of the preceding proof, v is the smaller leg. If s≤2b·b^(−2k), divide v²−2s+s² by v² and use v²≥(b−2)² b^(−2k). If s≥b(b−1)b^(−2k), use v²≤b² b^(−2k) and 2s−s²≥(2−2/b)s to get the still larger constant 2(b−1)²/b²−1. If both coordinates cross, the ratio is at least 2−b²/(b−2)²=c_b+4/(b−2)², since the smaller leg is ≥(b−2)/b. If neither crosses, it is at least b²−2, unless the denominator is zero when there is nothing to prove.

Sharpness uses actual points in the digit set. For k≥2 the vertical coordinates b^(−k) and (b−1)b^(−k) give gap v=(b−2)b^(−k). The first coordinate is the maximum of the cylinder whose digits before k+1 are zero. The horizontal coordinates b^(−(2k−1)) and 1−b^(−(2k−1)) give s=2b·b^(−2k), with both coordinates in D_b by reflection. The ratio tends to c_b as k→∞, because the positive s²/v² remainder tends to zero. This sharpens the open-window test, without constructing late violations for π.

## 2. Why irrationality exponent two does not settle the digit problem

The public [irrationality-exponent-two manuscript](https://github.com/openai/math/blob/main/preprints/The-irrationality-exponent-of-pi-is-2-September-24-2026/build/main.tex) is relevant as an upper bound if accepted, but even granting its conclusion does not resolve the digit target. In fact, **every finite decimal prefix** can be continued to an uncountable set of transcendental reals of irrationality exponent exactly two, using only aligned pairs 67 and 76 thereafter. None of those tails has a run of more than two equal digits. This follows more generally from [Kleinbock–Lindenstrauss–Weiss](https://people.brandeis.edu/~kleinboc/Pub/friendlyjournal.pdf) on fractal measures; here is an elementary proof in this setting.

Put independent equal weights on base-100 digits 67 and 76, and let μ be the resulting Cantor measure, with dimension δ=log 2/log 100. A level-k cylinder has mass 2^(−k). Conditional on a cylinder of containing interval length 100^(−k), any interval I of smaller length has relative mass ≤C(|I|100^k)^δ. To see this, go to descendant cylinders whose length is first no greater than |I|. Their prefix grid is spaced by at least that length, so I meets at most O(100) cylinders at that level; each receives relative mass 2^(−depth). Constants do not depend on the parent or I.

Fix τ>2 and dyadic Q. Reduced fractions p/q with Q≤q<2Q have mutual spacing at least 1/(4Q²). Choose k so 100^(−k) is just below Q^(−2). In each level-k cylinder only O(1) fractions in that denominator block can have a Q^(−τ) neighborhood meeting the cylinder. By the relative mass bound the fraction of mass hit in the cylinder is O(Q^(−δ(τ−2))), regardless of its address. Sum the cylinders and then the dyadic Q. Borel–Cantelli, followed by countably many rational τ>2, gives irrationality exponent at most two almost surely. The measure is nonatomic; Dirichlet gives the opposite inequality for every irrational, and algebraic numbers make up only a countable set. Rational affine changes preserve the irrationality exponent and transcendence, so placing an arbitrary finite prefix in front of such a tail does not change the conclusion.

Thus the proof barrier is specific to π and its base-10 orbit. The finite prefix, transcendence, and even the exact irrationality exponent taken together cannot do the job. This does not say that a proof using more of the manuscript's special structure is impossible, only that its numerical exponent alone cannot suffice.
