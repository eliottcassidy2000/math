# Three pure forms at the noncyclic gonality wall

Extend the seminar's \(3d<2r\) cyclicity argument to its first equality case. Let a noncyclic degree-\(n\) sphere cover have exactly \(r=3k\) branch fibers, each totally ramified. Suppose it admits an **independent** degree-\(2k<n\) sphere map, meaning the two functions generate the entire function field (automatic when \(n\) is prime). This includes the six-face, five-sheet example. The exact bidegree model is forced:
\[
 Q_2Q_3 L_1^n+Q_1Q_3 L_2^n+Q_1Q_2 L_3^n=0
\]
after allowing a nonzero constant on each term. Here \(Q_i\) are binary degree-\(k\) forms in the branch coordinate, with simple, pairwise disjoint roots; the \(L_i\) are three nonproportional binary linear forms in the independent coordinate. There is no loss from an abstract dimension bound: these three named products are the complete possible coefficient supports.

## Three groups, not just at most three

Use the irreducible bidegree \((2k,n)\) image of the two maps. At each marked branch fiber, its binary form in the independent coordinate is a pure power. (Every fiber has one point in the normalization and the bidegree gives degree \(n\) there.) Any set of at most \(n+1\) distinct pure powers is linearly independent by the Vandermonde determinant. The coefficient span has dimension at most \(2k+1<n+1\), so all observed distinct pure powers are independent. A functional selecting just one of these powers vanishes at every branch fiber not in that group. Since it is a nonzero form of degree \(2k\), each group has at least \(3k-2k=k\) points. Thus at most three groups. A functional vanishing on all observed powers has more than \(2k\) zeros and hence vanishes identically. With only two groups the equation is a ratio of two pure powers, forcing a cyclic degree-\(n\) extension; with one it cannot be irreducible. So exactly three groups occur, each of size \(k\). The coefficient of \(L_i^n\) vanishes on all \(2k\) roots from the other two groups; its degree now forces the claimed product.

## Exact unmarked contact test

Move the three roots of the linear forms to infinity, zero and one. Write the family on one chart as
\[
 f_x(y)=A(x)+B(x)y^n+C(x)(y-1)^n.
\]
At an unmarked fiber all \(A,B,C\) are nonzero. Any repeated root has \(y\notin\{0,1,\infty\}\) (there is a nonzero first derivative at one of those positions if it happens to be a root). Eliminating \(f=f'=0\) gives the parametrized discriminant curve
\[
 (A/C,B/C)=\big((y-1)^{n-1},-((y-1)/y)^{n-1}\big).
\]
The second derivative divided by \(n(n-1)C\) at such a collision is \((y-1)^{n-2}/y\ne0\). Thus each separate collision is a double root, even if several occur over the same branch coordinate. At a double root analytic completion of the square writes the branch locally as \(u^2=t^m \times\text{unit}\), where \(m\) is the contact multiplicity with that individual discriminant branch. The fiber is unramified on normalization if and only if **each** \(m\) is even. An even global discriminant valuation alone is not sufficient when there are multiple double roots at one fiber.

At a marked fiber the derivative in the base direction at its one root must be nonzero. The first-order perturbation comes from the other two powers with nonzero coefficients, and cannot have a root of order two in \(y\), since these powers have distinct logarithmic derivatives at a point that is a root of neither. If the constant term of the first-order perturbation vanishes, the local equation therefore has a tangent line to the fiber with ramification pattern one unramified root and a group of size \(n-1\) (the two Newton slopes, with the first slope at least one). This contradicts total ramification. The marked contribution to the discriminant is consequently exactly \(n-1\) at each point.

The binary discriminant has degree \(2(n-1)\) in the coefficients and hence degree \(4k(n-1)\) in the base. Removing the marked divisor of degree \(3k(n-1)\) leaves the necessary square divisor of degree \(k(n-1)\), with the sharper branch-by-branch even test above. Equivalently the singularities above the unmarked fibers have total delta invariant \(k(n-1)/2\); it is the sum of the local contact halves. This also equals the bidegree arithmetic genus minus the Riemann–Hurwitz geometric genus, so there is no unbudgeted singularity elsewhere.

## When the three forms are in a pencil

If \(Q_1,Q_2,Q_3\) are linearly dependent, any two span a basepoint-free pencil and define a degree-\(k\) map \(x\mapsto t\) of spheres. Dividing the model by \(Q_1Q_2Q_3\) shows it is a pullback of one bidegree-\((2,n)\) model along this map. Its three prescribed fibers are total, since the \(Q_i\) are simple. The primitive base model can have other branch values only with inertia a product of disjoint transpositions, by the preceding double-root computation and local normalization. To erase any such extra value upstairs, *every* preimage under \(x\mapsto t\) must have even local degree. That is impossible if \(k\) is odd. Hence for odd \(k\), pencil-type wall examples really are pullbacks of three-branch-point degree-\(n\) covers admitting a degree-two view. For even \(k\), the only possible extra values are fully even fibers of the rational base change; Riemann–Hurwitz allows at most \(\lfloor4-4/k\rfloor\) of them because each consumes at least \(k/2\) ramification. For \(k=2\), all triples of quadratic forms are either in a pencil or give the full Veronese conic in their projective parameterization. The rank-three alternative is not resolved here; the contact test gives an exact condition it would have to satisfy.
