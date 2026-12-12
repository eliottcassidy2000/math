# The exact orientation tax of forgetting Bose–Chowla clock coordinates

2026-12-12. [Hadamard's semilinear discrepancy formula](https://github.com/eliottcassidy2000/math/commit/f124eb8fc3d27c48fc150eb9433f86a72a21016c) can be evaluated in closed form and compared with the actual [clock-affine stabilizer and translations](https://github.com/eliottcassidy2000/math/commit/4c889c104feebd0949fcb5c60fa45bdac00325dc). For an odd prime power \(q=p^e\), the minimum average number of tournament orientation disagreements increased by forgetting the clock is exactly
\[
 \boxed{\frac{(q^2-1)(q-1)^2}{4}} .
\]
The comparison averages uniformly over each group separately. Cuts and global converse are not allowed in this calculation.

## Count the exchangeable ratios

For \(f\ge1\), let \(I_f\) count nonidentity elements \(a\in\mathbb F_{p^f}^{\times}\) that are Frobenius-equivalent to \(a^{-1}\). Write \(f=2^s u\) with \(u\) odd. Then
\[
 I_f=1+\sum_{t=0}^{s-1}(p^{2^t u}-1),\qquad
 I_{2f}=I_f+p^f-1 .
\]
Indeed \(-1\) always qualifies. For an element of order larger than two, its Frobenius orbit must have even length \(2v\), with \(2v\mid f\), and its halfway Frobenius power must invert it. It therefore lies in the norm-one subgroup of order \(p^v+1\), and conversely every member of such a subgroup qualifies except the identity. For each fixed 2-adic valuation \(t\) of \(v\), the subgroups are contained in the maximal one with \(v=2^t u\) (the ratio of exponents is odd). Two maximal subgroups with different \(t\) intersect only in \(\{\pm1\}\): their orders have gcd two, since a common odd prime divisor would force two different 2-adic valuations of the multiplicative order of \(p\). Counting their union gives the formula.

## Compare the two actions on the same vertices

Let \(N=q^2-1\). The clock group on the point bank consists of \(x\mapsto c x^{p^j}\) on \(\mathbb F_{q^2}^{\times}\). The unordered edge with ordered ratio \(a=y/x\) has an endpoint exchanger exactly when some Frobenius power sends \(a\) to \(a^{-1}\). There are \(N I_{2e}\) ordered pairs with that property. As in Hadamard's orbit argument, each exchangeable unordered edge costs one half on average, independently of the chosen tournament; each other orbit can be oriented consistently. The clock minimum is therefore \(NI_{2e}/4\).

The full unmarked point group is \(\Gamma L(2,q)\). Every independent pair is exchangeable, and the dependent ones are precisely the exchangeable ratios in the smaller field. Its minimum is \(N(q^2-q+I_e)/4\). Subtracting and using \(I_{2e}=I_e+q-1\) proves the boxed tax. For \(q=9\) the two averages are 220 and 1500, with exact extra cost 1280. The two minima can be achieved by the same tournament: optimize on each clock orbit of independent pairs (they already have fixed average cost for the full group) and orient the nonexchangeable dependent orbits consistently by their Frobenius ratio. This is a directional information loss from enlarging the symmetry group, not an ambiguity in the affine plane recovered from the unmarked graph.
