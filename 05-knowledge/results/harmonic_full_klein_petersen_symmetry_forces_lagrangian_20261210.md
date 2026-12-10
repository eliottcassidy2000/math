# Every symmetric admissible Petersen projection center is Lagrangian

December 10, 2026. [Gauss classified stabilizers in the Lagrangian subcollection](harmonic_binary_petersen_projection_center_symmetry_orbits_20261210.md). The [full Klein census](harmonic_dyadic_petersen_all_rank_six_charts_klein_count_20261210.md) allows arbitrary projection centers and therefore admits additional invariant lines at first sight, including nonsplit fifth-root lines. All those additional lines are forbidden by an exact duad collision.

**Theorem.** Over \(\mathbb F_{2^f}\), every admissible center outside the Lagrangian quadric section has *trivial* \(S_5\) stabilizer. Within the full Klein set the only nontrivial stabilizer is \(C_5\); exactly 24 centers have it if \(4\mid f\), and none otherwise. In particular the number of unlabelled smooth rank-six projection centers is \((D(q)-C(q))/120\): at \(q=16\) there are 77 smooth orbits and two singular orbits, for 79 in total.

## Why no involution or 3-cycle can stabilize a center

An admissible center gives distinct projected images of all ten duads, so its stabilizer acts faithfully on the projective quotient line. A transposition on the five labels fixes four duads, and a double transposition fixes two; both are incompatible with the single fixed point of a nonidentity projective involution in characteristic two.

Consider a 3-cycle over the algebraic closure. In the four-dimensional deleted permutation representation its fixed eigenspace has dimension two and its other two eigenspaces are the two eigenlines in the span of the triangle duads moved by it. That triangle span is a forbidden secant. An invariant center containing either eigenline therefore fails. The only remaining candidate lies wholly in the fixed eigenspace and equals it, so contains a binary point. Every binary point lies on a forbidden secant: a weight-one or weight-two vector is a marked duad, and a weight-three or weight-four vector is the sum of two distinct marked duads. This excludes order three without using the Lagrangian equation.

Thus any nontrivial stabilizer has order five by Cauchy's theorem and \( |S_5|=120\).

## The two extra Klein candidates collide, without any lookup table

Use the model as the sum-zero subspace of \(k^5\), sending a duad to the sum of two coordinate vectors. For a 5-cycle this has eigencharacters \(1,2,3,4\) in fifth-root notation, with no trivial character. Over the algebraic closure any invariant center is a span of two eigenlines; let \(u,v\) be the complementary characters in the quotient. Up to a fixed choice of coordinate ratio, the images of the duads of cyclic distance \(d=1,2\) have the form
\[
 \rho^{(u-v)i}\,R_d,\qquad
 R_d=\frac{1+\rho^{ud}}{1+\rho^{vd}},
\]
for \(i\in\mathbb Z/5\) and \(\rho\) primitive. Each of the two five-point orbits separately is injective. In characteristic two \(R_2=R_1^2\), so they intersect exactly when \(R_1\in\mu_5\).

If \(R_1=\rho^j\), then \(1+\rho^u=\rho^j+\rho^{j+v}\). All coefficients are binary, and the primitive fifth-root polynomial over \(\mathbb F_2\) is \(1+X+X^2+X^3+X^4\). Since the four-term relation has zero coefficient sum, it must be coefficientwise zero; the polynomial with all five coefficients one has odd sum. Thus \(\{0,u\}=\{j,j+v\}\), equivalent here to \(v=u\) or \(v=-u\). The distinct quotient characters leave exactly \(v=-u\), in which case \(R_1=\rho^u\) indeed. These two reciprocal quotient pairs give precisely the two non-Lagrangian invariant centers, since the alternating form pairs reciprocal eigencharacters and no others. Both are therefore forbidden. The four nonreciprocal quotient pairs give admissible Lagrangian centers, with no finite-field checks beyond this identity.

Frobenius preserves one of these nonreciprocal pairs only when \(q\equiv1\bmod5\): order-four multiplication cannot preserve a two-subset, and multiplication by \(-1\) preserves only reciprocal pairs. For a binary field this means \(4\mid f\). There are six order-five subgroups of \(S_5\), with four admissible centers each and no overlap (the stabilizer cannot exceed order five). Hence all 24 symmetric centers belong to the singular subcollection. The same involution argument and these exact collisions exclude every larger or nonsplit candidate.
