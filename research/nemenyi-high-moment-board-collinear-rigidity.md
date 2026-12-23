# High-moment distinct boards are actually collinear

Strengthens the [planar rigidity theorem](nemenyi-planar-rigidity-high-moment-board.md): every d×d array of distinct real coefficient vectors, d≥5, with equal row/column power sums of all linear projections through d−2 has affine span at most **one**. Thus the genuinely multiparameter additive-grid approach cannot produce high-moment boards, regardless of alphabet size. Scalar charts remain possible in principle.

## 1. A planar ideal moment trade is either collinear or two affine regular polygons

Let A,B be disjoint q-point sets in the real plane, q≥4, with equal moments through q−1. Denote their signed difference μ. If their union S is noncollinear, the following elementary argument places S on a conic.

First, any nonzero signed relation of degree r on ≤2r+1 points must be collinear. If a line contains ≥r+2 points and some target is outside it, cover the line and individually cover other points by linear factors avoiding the target, using at most r factors. Otherwise, for any target the other points are partitioned into radial line classes of size≤r; pair across classes, padding by dummy singleton classes to 2r positions if needed, and use ≤r factors. Either gives a forbidden separator. This statement is only needed for r≥2.

If three or more points of S lie on a line, multiply μ by its defining linear form. The surviving signed measure annihilates degree q−2 and has support ≤2q−3=2(q−2)+1. It is therefore collinear, so S lies on two lines. If instead no three are collinear and S is not on a conic, six points have independent degree-two evaluations. Choose one as the target, a conic through the other five avoiding it, and pair the remaining 2q−6 points. The product of that conic and q−3 pair lines has degree q−1, isolates the target, contradiction. Thus in every case there is a conic.

The reducible case of two distinct real lines is impossible for A,B with unit weights ±1. Multiplying by either line equation gives a nonzero relation on the other line, of degree q−2. Univariate interpolation requires at least q points on each line outside their intersection; there are exactly q on each, and no point at the intersection. For parallel lines, the surviving q weights are constant multiples of ±1. Equal cardinalities and power sums through q−2 determine the two sets since each has q/2 points (if q is odd equality of cardinality already fails). For intersecting lines, with t measured from the intersection, the relation requires Σ ε_i t_i^j=0 for every j=1,...,q−1. If both signs occur, pad the shorter sign list with zeros and apply Newton identities through degree q−1, which is at least the larger list size. Nonzero distinct t_i make equality impossible. If all signs agree, j=2 contradicts positivity. A nonreal singular conic has at most one real point unless it contains real lines, so it also cannot carry S.

For a smooth conic, apply an invertible real affine transformation. A parabola has chart (t,t²), so equal planar moments through q−1 imply equality of ordinary power sums through 2(q−1) (use t^a(t²)^b), determining A=B. A hyperbola has chart (t,1/t), t≠0. Equality of powers of t through q−1 gives common elementary symmetric functions e_1,...,e_{q−1}; the e_q differ since the sets are disjoint. Equality of reciprocal powers gives common e_{q−j}/e_q, forcing all intermediate e_j=0. A polynomial x^q+c cannot have q distinct real roots for q≥4. Hyperbola is excluded.

For an ellipse, transform to the unit circle, writing z=x+iy. The same elementary symmetric functions agree through q−1; since |z|=1 the relations e_{q−j}=e_q conjugate(e_j) force all intermediate e_j=0. Hence A and B separately consist of vertices of rotated regular q-gons, in the common affine ellipse chart. In particular every centered scalar projection of either set has third moment zero: on the unit circle frequencies ±1,±3 sum to zero over a regular q-gon for q≥4. Affine transformation preserves this property.

## 2. Delete one point from each shore

Take q=d−1. The preceding planar theorem already puts the entire board in a plane. A row and column through any cell share exactly that cell; deleting it from both creates the above ideal moment trade of size q. By equal first and second moments the affine spans of the two resulting sets agree (positive covariance range equals centered span).

Suppose a row is noncollinear. At most one of its d possible deletions can be collinear: two such deletion sets share d−2≥3 distinct points, forcing their two lines to agree and contain the full row. For every other deletion, Section 1 shows the remaining q points form an affine regular q-gon, thus their centered third moments vanish.

Choose a generic linear projection with distinct scalar values a_i on the row, centered so Σa_i=0. Let S_j=Σa_i^j. Deleting a_i leaves mean −a_i/q; its centered cubic sum equals
[
S_3+\frac{3S_2}{q}a_i-\frac{(q+1)(q+2)}{q^2}a_i^3.
]
At least d−1≥4 distinct values a_i must be roots of this nonzero cubic, impossible. Every row is therefore collinear; equal first/second moments put every column on the same affine line. QED.

Three archive bridges: [July conic-pair JC fibers](https://github.com/eliottcassidy2000/math/commit/15784205767170a5e0190d55090550c63cdcffcf), [March polygon/simplex/dihedral unit circle](https://github.com/eliottcassidy2000/math/commit/0772e821642acd0aa1d878ec293c8ca7a6d64293), [third-order reflection E2 translation-blind test](https://github.com/eliottcassidy2000/math/commit/326b4004cbdeffe32a9574eaf7bf39199e8fbabd). The proof combines conic support, regular polygon Fourier cancellation, and exact third-order deletion. This is a restriction on independently variable linear charts, not on nonlinear or fixed scalar offset constructions, and does not resolve Andrica.
