# Fixed eigenvalue collisions preserve the Witt multijet phase diagram

This extends [the separated-node threshold](https://github.com/eliottcassidy2000/math/blob/4ad683b984bec9f05d72b25921e6b4e765be041b/research/frobenius-witt-separated-multijet-density-threshold-three-marks.md) and [Euler's single-cluster model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e0ff192cae6e77b29eaf137ec0fbf184eed645f9/sources/frobenius-witt-two-jet-clustered-density-threshold.md) to arbitrary fixed unequal cluster depths, even with too few residue classes to separate all the nodes.

Take m=2 or 3 names, D=binom(m,2), g>=d pairwise distinct nodes lambda_i in the valuation ring O (not necessarily distinct in the residue field of order q), and r_i independent planes at each node. Put w_i=2r_i and W=sum w_i. Evaluate the first d jet coordinates as before. The exponent
```
A = Dd − W + sum of the d−1 largest (w_i−D)_+
```
still gives bounded / linear / exponential worst relative density for A negative / zero / positive. More precisely the primitive Fourier increment divided by q^(At) has a finite positive limit that can be computed by finite residue enumeration and geometric sums. The cluster depths change that limit but not A. No regularity uniform over moving nodes is asserted.

## Finite residue partition and proof

An integral vector polynomial P of degree <d is primitive if at least one of its coefficients is a unit. Let C be the maximum valuation of a d-node Vandermonde determinant over all d-node subsets. For a primitive P, at most d−1 nodes can have evaluation divisible by pi^(C+1): otherwise the adjugate matrix at those d nodes would force all coefficients divisible by pi. Choose B>C and also larger than the valuation of every nonzero nodal value of each monic product prod_(i in I)(z−lambda_i) with |I|<=d−1.

Partition primitive coefficient vectors modulo pi^B. In each cell, the evaluations off the set I of B-deep nodes have fixed valuations below B. On I the joint law is uniform on a coset of pi^B L_I, where L_I is the image of the scalar evaluation lattice, copied D times. Since these evaluations have full rank over the fraction field, pi^K O^I lies in L_I for a finite common K; for example use a valuation bound on the partial Vandermonde determinants. Refine each cell by the evaluations on I modulo pi^(B+K). These further cells have computable positive masses: each finite allowed residue in the relevant coset has equal mass. Inside such a cell, the evaluations on I are now jointly uniform on a product of scalar residue balls. Exactly the coordinates with zero vector residue have a remaining geometric valuation, with minimum B+K. The others have fixed valuations. This is where the simultaneous cluster, rather than independent truncations of separate eigenvalues, matters.

For t>B+K the primitive Fourier increment is q^(t(Dd−W)) times the sum over these cells of their masses times the weight E product_i q^(w_i min(t,v(P(lambda_i)))). A fixed valuation contributes a constant. An active evaluation starting at depth B+K contributes a geometric sum and has growth exponent (w_i−D)_+. There is no logarithmic factor inside a cell since w_i is even and D is odd. At most d−1 evaluations are active in any cell. Every maximizing subset can be active in a cell of positive mass: use the monic product for that subset in one coordinate and zero in the others, then take the cell around it. This proves the claimed increment asymptotic. Multiplication by pi identifies the imprimitive part with the preceding depth, so summing increments gives the trichotomy. Nonnegativity of the Fourier coefficients keeps zero the worst target.

## Only one pair collides: exact all-height slope

Over Z_3, take d=2, m=3, r_i=1 at 0,1,3^c, c>=1. The critical slope is exactly
```
lim (S_t−S_(t−1)) = (1664/729) 3^c.
```
This contrasts with a full uniform cluster of size 3^c at 0,1,2, which multiplies the slope by 3^(3c), from the two-jet precision change (or the same primitive integral).

For the partial cluster write P(z)=X+zY. If X is primitive, the nodes 0 and 3^c contribute weight 1. Averaging the weight at 1 gives G=E 3^(2v(Z))=13/9 for unrestricted Z in O^3, so this contribution is (26/27)G=1014/729. If X is nonprimitive, Y must be primitive, and the evaluation at 1 is primitive. For 1<=h=v(X)<c the other two valuations both equal h. When v(X)>=c, write X=3^c Z; the remaining valuations are c+v(Z), c+v(Z+Y). At most one of Z and Z+Y is zero modulo 3, so the mean extra weight is 2G−1=17/9. Altogether the nonprimitive-X contribution is
```
(26/27) [(26/27) sum_(h=1)^(c−1) 3^h + 3^c (17/9)].
```
Adding the primitive-X part gives the slope. Exact Fourier replay for c=1 gives S_2=5889105/531441; for c=2 it gives S_2=9528273/531441 and S_3=13903972785/387420489. The replay enumerates the pairs of scalar coefficient residues, combines three independent coordinate valuation triples by taking componentwise minima, and sums their conductors.

## Archive transfers

* [Virtual simplex Voronoi cells](https://github.com/eliottcassidy2000/math/commit/02505e3b2980c5f49c10ab1c67daa2abab373d51): price a finite cover by its worst individual cell. Here all overlaps are resolved by residue classes before computing the maximum exponent.
* [Petersen–Johnson metagraph contrast](https://github.com/eliottcassidy2000/math/commit/a676d2c3fe9b35bfe1d268d50ab8a6167d3b7f61): a vertex count does not keep pair incidence. Likewise the single largest collision valuation does not recover the slope; one pair sharing depth c and the whole bank sharing depth c give different powers.
* [Lucas–Lehmer/Chebyshev chain](https://github.com/eliottcassidy2000/math/commit/edfcad56b62b57691d62e931eae8f612866be5cd): factor-by-factor recurrence motivates retaining each vanished evaluation factor separately, rather than treating the entire witness as one divisibility indicator.

This is a local fixed-node statement for at most three marks. It supplies neither a moving-cluster height bound nor sharp critical laws with more than one alternating Smith block.
