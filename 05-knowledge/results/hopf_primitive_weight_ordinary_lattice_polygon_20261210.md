# Hopf rank two: the primitive-weight lattice filter fails only on a triangle

nemenyi, 2026-12-10. Strengthens the [finite-isotropy criterion](https://github.com/eliottcassidy2000/math/commit/4cb6601639c660ac0edfc8ceef71b9b1e93b7a5c) and the [four-direction argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796920573175569). For a finite collection of primitive weights in \(\mathbb Z^2\) spanning rank two, identify signs and repetitions. There is a pair of independent weights whose integer span retains **exactly two directions**, unless the entire collection is a three-direction triangle \(\{a,b,a+b\}\), up to signs. In the exceptional case the filter indeed fails for every pair. In an effective torus representation at a fixed point \(a,b\) are then an integral basis.

Consequently, in the **Euler-sign** version of Hopf with effective \(T^2\)-symmetry, every fixed component with all weights primitive and with a direction set not of this exceptional form contributes positively to Euler characteristic. This uses the finite-isotropy reduction to [Nienhaus–Wulle's two-line theorem](https://arxiv.org/html/2610.22173v1#S1.ThmtheoremE). If no component is an exception and all weights are primitive, \(\chi(M)>0\). This is not the full rank-two case: nonprimitive weights and the unimodular triangle remain outside this test.

## Proof of the lattice theorem

Let \(V\subset\mathbb Z^2\) be the centrally symmetric set containing both signs of each direction, each represented by its unique primitive vector. Let \(P=\operatorname{conv}(V)\). Assume every pair fails.

1. **Every marked direction is parallel to a side.** Fix \(a\in V\), and choose \(b\in V\) maximizing \(D=\det(a,b)>0\). Since \(a\) is primitive, it extends to an integral basis and
   \[
   \mathbb Za+\mathbb Zb=\{x\in\mathbb Z^2:D\mid\det(a,x)\}.
   \]
   A third direction in this lattice must have determinant \(\pm D\) with \(a\) (zero would be the direction of \(a\)). After a sign change it gives a second point on the maximizing supporting line. Thus that face of \(P\) is a side parallel to \(a\).

2. **Every mark is a vertex, and each side has vector equal to a mark.** For \(N\) directions the polygon has at least \(2N\) sides, the opposite sides for the \(N\) distinct marked directions. It has at most \(2N\) vertices because \(|V|=2N\). Hence equality holds: every point in \(V\) is a vertex, and every side direction is marked. If a side parallel to \(a\) has vector \(q a\) after orientation, then \(q\) is a positive integer because \(a\) is primitive. The half-difference of its two endpoints belongs to \(P\) by central symmetry, so \((q/2)a\in P\). Extremality of \(a\) implies \(q\le2\). If \(q=2\), \(a\) would be the midpoint of distinct points \(x,-y\) of \(P\), where \(x,y\) are the side endpoints with \(x-y=2a\). They are distinct because the supporting line does not go through the origin. This is impossible. Thus \(q=1\).

3. **The boundary forces the six-term recurrence.** Fix a vertex \(a\), choose coordinates in which \(a=(1,0)\), and let \(h>0\) be the maximum height of \(P\). The horizontal side at each of \(\pm h\) has width exactly one by step 2. At height zero the width is two, since the two radial vertices are \(\pm a\). Horizontal slice width is concave in height (interpolate the left and right endpoints), so at every height strictly between \(-h\) and \(h\) the width is greater than one. It follows that
   \[
   \partial P\cap(a+\partial P)
   \]
   has exactly two points: at a height in \((-h,h)\) the two equal-width intervals differing by a horizontal shift of one have no coincident endpoints, and at the two extreme heights their width-one intervals touch at precisely one point each. If \(v,a,w\) are consecutive vertices around \(P\), then \(v-a,w-a\in V\) by step 2, so \(v,w\) are these two points. But \(a-v\in V\) and \((a-v)-a=-v\in V\) as well, so \(a-v\) is one of the two points and cannot equal \(v\), since consecutive vertices are not collinear. Therefore \(w=a-v\).

For successive vertices \(a_0,a_1\), the recurrence \(a_{i+1}=a_i-a_{i-1}\) gives precisely \(a_0,a_1,a_1-a_0,-a_0,-a_1,a_0-a_1\), and then returns to the initial ordered pair. The six are distinct because \(a_0,a_1\) are linearly independent. After a sign change this is the asserted triangle; conversely each pair of those three directions generates the same lattice. For an effective isometric torus action all weights at a fixed point generate the full character lattice: an element annihilating them would have the identity differential at the fixed point and therefore be the identity isometry. The exceptional triangle is consequently unimodular.

The proof uses primitive directions twice: divisibility by a determinant detects actual lattice membership at a fixed primitive anchor, and a parallel integral side vector is a multiple of the primitive radial vector. Replacing nonprimitive weights by their primitive directions changes the finite-isotropy problem, so the proof does not extend that way.
