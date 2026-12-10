# Rigidity of equal-size moment banks on an ellipse

2026-12-10. A converse to [Shannon's rational rotated-hexagon construction](https://github.com/eliottcassidy2000/math/commit/8b9f00e407e524ee4e27b807d8357ccd87dea6cb), complementary to [the signed conic threshold](odd_power_cancellation_rank_three_conic_classification_20261210.md). Here both banks have equal unit weights and must lie on the *same* nondegenerate real ellipse. All moments refer to every polynomial in the two coordinates, not just powers of one projection.

**Maximum matching.** Two different n-point banks (multisets allowed) agree through degree n−1 if and only if, in circular coordinates for the ellipse, they are different rotations of the regular n-gon. Thus their points are distinct and their supports disjoint. Their first discrepancy is at degree n; degree n already determines the bank.

**Rational refinement.** For n≥3 the only possible sizes of a nontrivial rational pair of this type are 3, 4 and 6. On a given rationally centered ellipse \(v^\mathsf T Qv=1\), with rational symmetric positive-definite Q and at least one rational point, sizes 3 and 6 work exactly when det Q has square class 3, and size 4 works exactly when det Q has square class 1. Hence the triangle, square, and hexagon classification is forced here by moment rigidity, not assumed as an orbit construction.

## 1. Dual coefficient comparison

Send the ellipse by a real affine isomorphism to the unit complex circle. A polynomial of total degree ≤d on that circle is a linear combination of \(z^j,\ -d≤j≤d\) (use \(\bar z=z^{-1}\)). Negative moments are conjugates of positive ones, so test just the complex power sums \(s_1,\ldots,s_d\), besides the common cardinality.

Write the two monic root polynomials as \(P(z)=z^n+a_1z^{n-1}+\cdots+a_n\) and \(P'(z)=z^n+a'_1z^{n-1}+\cdots+a'_n\); the prime here labels the second polynomial, not a derivative. Newton identities equate coefficient prefixes and moment prefixes. All roots lie on the unit circle, so each polynomial is self-inversive:
\[
       a_j=a_n\overline{a_{n-j}},\qquad |a_n|=1
\]
and likewise for the second. Matching through n−1 gives common intermediate coefficients. If the constant terms agree then the polynomials (and hence the multisets) agree. Otherwise subtract the two self-inversive identities for every intermediate j; every intermediate coefficient is zero. Thus both polynomials are \(z^n+c\) with different |c|=1. Conversely these have zero positive power sums through n−1, and their nth power sums are −nc, so the difference is detected exactly at n.

## 2. Exact near-boundary family

More generally let 1≤k≤(n+1)/2. If distinct banks agree through degree n−k, then their constants must differ: when the constants agree, the unknown coefficients are determined by the common prefix upon conjugate reversal. When the constants differ, subtraction forces every common coefficient with \(k≤j≤n-k\) to vanish. Consequently both polynomials have the common form
\[
   z^{n-k+1}q(z)+c\,q^*(z), \qquad
       q(z)=z^{k-1}+a_1z^{k-2}+\cdots +a_{k-1},
 \quad q^*(z)=z^{k-1}\overline{q(1/\bar z)} ,
\]
with the same q and different |c|=1. Conversely any two members of this family with all their roots on the circle have the stated moment matching, by their coefficient prefixes. If q has all roots strictly inside the disk, this works for **every** |c|=1: \(z^{n-k+1}q(z)/q^*(z)\) is a finite Blaschke product of degree n, so its phase on the circle increases strictly by 2πn (each elementary factor contributes its positive Poisson kernel). The value −c is assumed at n distinct points on the circle. Different c therefore give disjoint banks. This provides a strong sufficient range without claiming it is necessary for other q.

## 3. The fixed rational ellipse

Once a maximally matching rational pair exists, either rational bank consists of a full regular n-gon in circular coordinates. Let R be its one-step rotation in the centered original coordinates. For n≥3 two adjacent rational vertices are linearly independent; their images under R are rational too, so R∈GL₂(Q). Its trace \(2\cos(2\pi/n)\) is a rational algebraic integer and hence an integer. Only n=3,4,6 are possible for n≥3.

For a symmetric form matrix \(Q=\begin{psmallmatrix}a&b\\ b&c\end{psmallmatrix}\), the corresponding π/2 rotation is
\[
 J=(\det Q)^{-1/2}
               \begin{pmatrix}-b&-c\\a&b\end{pmatrix}.
\]
Direct multiplication gives J²=−I and \(J^\mathsf TQJ=Q\). The angle-θ map is \(\cos\theta\, I+\sin\theta\,J\), with either orientation. For the three allowed angles, cos is rational; the map is rational precisely when \(\sin\theta/\sqrt{\det Q}\) is rational, which yields square class 3 for 3 and 6, and class 1 for 4. Conversely a rational point on that ellipse gives infinitely many rational points by the line parametrization of a rational conic. Each one gives a rational orbit under the admissible rotation. Choose two points outside each other's orbit. Thus the same ellipse never supports both the square case and either triangular or hexagonal equality case. The argument identifies the three planar regular-tiling polygon types in this moment problem; it is not a transition to the Platonic solids or a Pollock coverage proof.
