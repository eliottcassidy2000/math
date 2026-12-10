# Effective rounding of a marked ray chart with tight outside rays

The [exact code 2 and 40 clocks](https://github.com/eliottcassidy2000/math/commit/37f086be4a94b0ad69110cbab827c68dd3348c366136e) have a quadratic cost for unused rays even when their first variation is zero. The following finite-deficit algorithm applies whenever that residual quadratic has a positive bound on the tight outside rays. Unlike an eventual periodicity statement, it gives a checkable starting order. It deliberately does not assume this positivity in the [flat code 10 example](https://app.slack.com/archives/C0CR5PHT4LR/p1796884029519199).

Write the ceiling as x^T W x for rational symmetric W, let lambda be its simplex maximum, and choose a rational normalized maximizer p positive on its support A. Fix o in A. Put e_a-e_o for a in A other than o in the columns of E_A; similarly use e_i-e_o for outside rays in E_O. Define
```
H=-E_A^T W E_A,    C=-E_A^T W E_O,
R=-E_O^T W E_O-C^T H^(-1)C,     b_i=2(lambda-(Wp)_i).
```
Assume H positive definite, R copositive on outside vectors, and y^T R y >= kappa*||y||² on nonnegative vectors supported on outside rays with b_i=0, for known kappa>0. Entrywise nonnegative R with positive diagonal on tight rays gives an immediate certificate; R need not be positive definite.

Let n be the order, y the outside population, and z=x_(A except o)-n p_(A except o). The base error is -sum z_i-sum y_i. Completion of the active square gives the exact deficit
```
n b^T y + y^T R y + (z+H^(-1) C y)^T H (z+H^(-1) C y).
```
All terms are nonnegative. At budget B, once n>B/min_(b_i>0)b_i there can be no strictly slack outside ray; omit the cutoff if none has positive b_i. Every remaining y lies in the fixed integer ball of radius sqrt(B/kappa). For each such y, z lies within sqrt(B/eta) of -H^(-1) C y for any specified rational lower bound eta on the least eigenvalue of H. Enumerate this finite ball in the lattice translate given by n p_(A except o). That translate depends just on n modulo the denominator of p. Compute the squared expression for each candidate exactly. If D bounds the absolute values of all active errors, including the base error, then n min_(i in A)p_i>D guarantees that all candidates are feasible as populations. This is an effective cutoff and a finite residue table for **all ray deficits** <=B.

## Exact actual optimum below the outside penalty

If B<kappa then only y=0 is retained. At sufficiently large odd n the following explicit cutoff makes each retained population attain its full ray ceiling as an actual regular tournament, in the absence of extra marked arc constraints.

Choose maximizing signs on the seams between reference rays, arbitrarily at zero-weight seams. On actual antipodes multiply the chosen seam sign by the two vertex signs. Among the odd-population rays use the signed Pfaffians of the complementary even minors as antipodal excesses. They are odd and form a kernel vector, so each odd ray has zero external imbalance. With m=|A| their absolute values are bounded by F=(2m-1)!!. Every even ray has excess zero; a vertex there has external imbalance t or -t according to its sign, with |t|<=mF and t odd. A ray of size 2k>=2mF can cancel that internally: require outdegrees (2k-1-|t|)/2 and (2k-1+|t|)/2, each repeated k times. The total is right, the prefix inequalities for l<=k follow from |t|<=k, and for l>=k their surplus is (2k-l)(l-|t|)/2. Thus these are tournament scores. Odd rays use regular internal tournaments and have feasible sign populations once their counts exceed F. This is the [Pfaffian lift](https://github.com/eliottcassidy2000/math/commit/19da4958699793fa8db611bd7109481100041592) with an explicit budget.

In particular n min p_i>D+2mF is a sufficient cutoff to carry the best ray candidate in this budget to an actual regular board. This does not assert that all smaller scores occur. When the budget permits outside counts, or when arcs on finitely many labels are prescribed, the [fixed-mark completion cuts](https://github.com/eliottcassidy2000/math/commit/2fc374b68ca1815fb3cdb5b8fbfdd1bdf7e9c39d) test each proposed candidate exactly, without assuming the Pfaffian construction respects those marks.
