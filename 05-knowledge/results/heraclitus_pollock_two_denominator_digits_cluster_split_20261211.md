# Two denominator digits force a sharp local split in the degree-27 Pollock chart

Extension of [Cauchy's one-denominator-digit obstruction](https://github.com/eliottcassidy2000/math/commit/19afda235f61b70f4467885aca2f3a3053c41e31/05-knowledge/results/cauchy_pollock_degree27_3adic_one_denominator_digit_obstruction_20261211.md) and the [local label factorization](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cauchy_pollock_degree27_everywhere_local_factorization_20261211.md). The archive [Pincherle derivative draw](https://github.com/eliottcassidy2000/math/commit/ef4228d223195223ea96cb97bcd096113bc0ce81) motivates keeping a second derivative read after the first read vanishes. This is a necessary condition for a candidate clock, not a disproof of Pollock.

Use the same monic integral (u_9,w_3) over ℤ₃, squarefree outer reduction, and degree-at-most-13 shifts (k_2,k_4) with the exact (3\times3) chart labels in each outer fiber. Assume (F_j=9k_j) are both integral. By Cauchy's obstruction at least one (F_j) is primitive and ū=(v^3) for a monic cubic (v\in\mathbb F_3[T]). Make the additional **simple-level assumption**: for each outer residue (y) the three roots of (v(T)-y^{1/3}) are simple. In particular this is automatic when the outer reduction is irreducible and (v'\ne0): in characteristic three (v') has degree at most one, and its critical value (if any) lies in ℱ₃, unlike (y^{1/3}). The simple-level assumption does not cover the inseparable (v) branch.

**Result.** The nine residue clusters all have three roots. Each cluster is of one of two types: all three roots separate at distance exactly (3^{-1}), or all three separate at distance exactly (3^{-2}). There are at most four clusters of the first type and at least five of the second, and at least one of the first. In a second-type cluster, its three chart pairs form a grid row, a column, or the graph of a bijection of the two three-element label sets. If the outer cubic reduction is irreducible, there are **exactly three first-type clusters and six second-type clusters**, one and two respectively in every outer fiber.

## Proof

All roots lie in the common unramified splitting field from the established label bijection. Work in its integers with uniformizer 3. The cluster at residue ā consists of three roots of (u(T)-\theta) for one lift θ of the outer value. Two distinct roots in that fiber differ in some chart label by a unit; integrality of (F_j) therefore bounds their mutual difference valuation by 2.

For any lift (a) of the residue, write the three roots (a+3z_i). Factoring (u(a+3Z)-\theta) over the nine roots and dividing by 27 gives an integral polynomial whose reduction is a nonzero constant times \(\prod_i(Z-\bar z_i)\): the three close factors supply the 27, and the six distant factors reduce to nonzero constants. Its linear coefficient is (u'(a)/9) and the quadratic coefficient is (u^{[2]}(a)/3), with square brackets denoting a Hasse derivative. In particular (u'(a)/9) is integral at all nine residues. Because ū is a cube, (u'\in3\mathbb Z_3[T]); the reduction of (u'/3) has degree at most eight and vanishes at all nine residues. Thus (u'\in9\mathbb Z_3[T]) globally, as is (u^{[2]}=u''/2).

Write (D=\overline{u'/9}) and (h=\overline{u^{[3]}}=(v')^3). The reduced scaled polynomial at (a) is now a constant plus (D(\bar a)Z+h(\bar a)Z^3), with (h(\bar a)\ne0). It is either separable, giving three distinct first digits, or a cube of a linear polynomial, giving three equal first digits. In the latter case the valuation bound forces the next digits to be pairwise distinct. This also identifies the two types exactly by (D(\bar a)\ne0) or (D(\bar a)=0). The derivative of a monic degree-nine polynomial divided by nine is monic of degree eight, so (D) cannot vanish at all nine residues.

## The denominator budget and the marked rows

Pick a primitive (F_j). It vanishes modulo 3 at all nine residues because its actual values on chart roots are 9 times integral units or integers. At a first-type cluster two of its points have difference valuation exactly 1. The divided difference of (F_j) on them is divisible by 3, so (\bar F_j'(\bar a)=0). Thus every first-type cluster costs at least two roots counted with multiplicity in (\bar F_j), and every other cluster costs at least one. Degree at most 13 leaves at most four first-type clusters. If the outer reduction is irreducible, Frobenius permutes its three fibers transitively, and the number of first-type clusters is a positive multiple of three. The only possibility is 3.

For a second-type cluster, choose its common lift (a\bmod9) and write its roots (a+9z_i). Reduction of ((u(a+9Z)-\theta)/9^3) is a cubic with roots (\bar z_i), cubic coefficient (h(\bar a)), and quadratic coefficient (u^{[2]}(a)/9=D'(\bar a)/2\bmod3). Both charts are affine in this digit:
```
k_j(a+9 z_i) = F_j(a)/9 + F_j'(a) z_i  (mod 3).
```
The constant is integral because (F_j(a)\equiv F_j(a+9z_i)\equiv0\pmod9). Each chart is constant or injective on the three points, and they cannot both be constant since chart labels distinguish points. This gives exactly the three permitted forms. There is a further local identity for either chart:
```
sum_i k_j(a+9 z_i) = - bar(F_j')(a_bar) D'(a_bar) / (2 h(a_bar)).
```
An injective chart has sum 1 by the actual reduced chart cubic, so (D'(\bar a)\ne0). In particular every second-type residue is a **simple** root of (D); for each injective chart its derivative at that residue is fixed by the displayed equation. A constant chart instead has derivative zero. These are finite jet constraints, not a guarantee of a lift.
