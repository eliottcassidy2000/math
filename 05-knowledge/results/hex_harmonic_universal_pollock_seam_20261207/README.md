# The square–triangle–hexagon dictionary and a universal three-row Pollock seam

## One new identity that works for all five solids

Let f be any polynomial of degree at most three with f(1)−f(0)=1. Let a,b,c be positive integers with a<b and

    c(b−a)=a+b.

For any integer t≥0 make the two triples

    X=(at, bt+c+1, (a+b)t+c)
    Y=(at+c, bt+1, (a+b)t+c+1).

Then **Σf(Y)−Σf(X)=1**, exactly. Indeed ΔΣx^j is 1 for j=1,2,3 and 0 for j=0. At t=0 the offsets differ only by replacing 0 with 1 after sorting. For j=2 the potentially varying coefficient is proportional to ca−cb+(a+b); for j=3 the two potentially varying coefficients are proportional to (a+b)[ca−cb+(a+b)] and to a c²−b(c²+2c)+(a+b)(2c+1). They vanish by the stated relation. This proves a reusable exact unit edit for all Fermat polygonal polynomials, all five Platonic polynomials, and any third-degree normalized simplex rule at once. It proves existence of both adjacent sums on these rails, not at prescribed heights.

The condition is the involution c=(b/a+1)/(b/a−1), a rational slope-to-offset transform. For every c≥2 the primitive slopes are ((c−1)/g,(c+1)/g,2c/g), where g=gcd(c−1,2). In particular **the ratio 3/2 selects c=5 and the three rates (2,3,5)**:

    (2t, 3t+6, 5t+5)  →  (2t+5, 3t+1, 5t+6).

As checks, t=0 gives tetrahedral 91→92, octahedral 231→232, and cube 341→342. No appeal to dynamics is needed for this identity. It is also not a density result: for a fixed Platonic f, the lower height grows at least as a positive constant times (c(t+1))³ for t≥0,c≥2. Counting the pairs gives O(X^(1/3)log X) marked heights below X, insufficient by itself for a Pollock proof.

## The harmonic signal on the six-vertex core

Use the [earlier matched opposite-triangle board](../twenty_four_attachment_relays_20261207/README.md). Each bank is a directed triangle; Aᵢ→Bⱼ exactly when i=j. Reverse both cycles simultaneously. Both boards have 45 paths and every single-apex readout agrees. The two-apex difference is nonzero, as previously seen at 305 versus 297 and in the degree-three/four Walsh energies.

Keep a→b, let a beat only old vertex i and b beat only old vertex j, and read the complete 6×6 difference. In bank order A,B it factors exactly as

    8 [[1,−1],[1,−1]] ⊗ C,
    C=[[0,−1,1],[1,0,−1],[−1,1,0]].

Verified by the attached subset DP over all 36 ordered singleton settings. C kills the mean and CᵀC=3I−J. On the two-dimensional zero-sum plane C is a quarter-turn times √3; its nonzero Fourier modes have eigenvalues ±i√3. The six-vertex probe has rank two and both nonzero singular values are 16√3. It reads a signed area between mean-free triangle patterns, not a score norm. In particular one must retain the relative phase of the two probes, not only their magnitudes or their single readings.

There is a related but distinct cubic detector on the same plane. For offsets (x,y,−x−y), half their squared norm is x²+xy+y², the triangular/hexagonal lattice norm. Their cubic sum is −3xy(x+y), a harmonic polynomial on the plane. The radial part survives rotation by 60 degrees, while the cubic detector changes sign under it. For any cubic f(z)=A z³+B z²+C z+D, a centered triple reads

    3 f(t) + (3At+B) Σxᵢ² + A Σxᵢ³.

Thus two triples can share the same hexagonal norm and still give different sums. On a square offset lattice with reflected pairs, the odd component is canceled by construction; the norm is x²+y² instead. The six-vertex operator is bilinear and the figurate detector is cubic, so these are not the same observable; they are two exact ways of seeing phase once the radial statistic has been removed.

## Why forcing every center to move alike misses unit edits

For any same-length affine edit (t+xᵢ)↔(t+yᵢ) with a fixed nonzero cubic leading coefficient, a translation-independent gain requires equal offset sums and equal squared sums. Then every octahedral gain is a multiple of four: O_n=(2n³+n)/3, and modulo 6, n³≡n, so the cubic-sum change is divisible by 6. For the tetrahedral sequence a translation-independent unit gain is possible with four rows, e.g.

    (t,t+2,t+2,t+2) ↔ (t+1,t+1,t+1,t+3),

the two alternating halves of a third finite difference. Three rows cannot do this. For two triples with equal first and second sums, the monic polynomials with those triples as roots differ only in the constant, and a unit tetrahedral gain would require their products to differ by 2. Translate the smallest root of the first triple to zero. The other polynomial has roots with absolute values 1,1,2, since its nonzero constant is ±2. To have nonnegative root sum and pair-product sum, the only surviving sign pattern is (1,1,2), but it would force the remaining first-triple roots to have sum 4 and product 5, impossible. Common roots would make the product difference zero. Thus four is sharp for this uniform-shift mechanism.

The universal edit above beats this obstruction by changing rates, not by finding a more complicated equal norm.

### The exact 1:1:2 octahedral rail and its limit

A separate example is (t,t+6,2t+8) → (t+1,t+1,2t+9); it gives O-sums 490→491 at t=0 and always gains one. In fact the (1,1,2) fixed-rate pattern has only this and its reflected version up to a common change of t-origin, exchanging sides, and exchanging the two equal-rate rows. Here is the calculation.

Center the equal-rate pairs at t and t+2g, with offsets ±r and ±a, and put the double-rate terms at 2t+c+g and 2t+c respectively. This is forced by matching quadratic coefficients. Matching the linear coefficients is equivalent to a²−r²=2gc−3g². The constant difference in the second-minus-first direction is

    g [10g²+8a²−2c(c+g)+1].

The offset center t may be half-integral, but c,g are integers and 2a,2r are integers of the same parity. Gain ±1 forces g=±1; reverse the roles to use g=1. Now (2c+1)²−(4a)² is 25 for gain −1 and 21 for gain +1. Checking the factor pairs of 25 and 21, with r²=a²+3−2c, leaves (a,r,c)=(3,0,6) or (0,3,−3), both of gain −1 in the chosen direction. For t≥3 the latter centered example is (t+2,t+2,2t−3) versus (t−3,t+3,2t−2). The two are reflections up to shift and exchanging sides.

There is also a two-parameter barrier if all three rows are affine with **fixed matching nonzero linear slopes** across the edit. A constant gain requires Σδᵢ vᵢvᵢᵀ=0, where δᵢ is the offset change and vᵢ the slope vector. Three nonproportional directions in a plane have independent rank-one forms (put the first two on the coordinate axes and use the off-diagonal term for the third). With two directions only, the single row in one direction cannot change; the remaining pair reduces to a one-variable two-row edit. For positive primitive slopes a,b, matching the quadratic coefficient forces (δ₁,δ₂)=g(b²,−a²); matching the linear coefficient makes the two pair midpoints proportional to their slopes. Their constant octahedral gain is g(b²−a²)[g²(a⁴+a²b²+b⁴)+2]/6, which is zero or has magnitude >1. So a genuine two-direction fixed-affine unit edit needs a fourth nonconstant row or some different mechanism. The universal c-parameter family evades this because its slope field changes with c.

## Square and hexagonal Collatz arithmetic

Let ω=e^(2πi/3). The triangular lattice is Z[ω]; the regular hexagonal honeycomb is its Voronoi dual. The square lattice is Z[i]. The sign rails (3z±1)/2 extend algebraically to both; z↦−z exchanges the rails. But these lattices encode different local information:

- In Z[ω], 3=−ω²(1−ω)² ramifies and 2 is inert (the mod-2 quotient is F₄).
- In Z[i], 2=−i(1+i)² ramifies and 3 is inert (the mod-2 quotient has a nonzero nilpotent).

On the integer line both restrict to the same odd address z≡1 modulo 2. In the hex plane the three nonzero mod-2 residue classes are rotated by the units, but only one has the +1 branch for the fixed real unit. Thus the extra rotation does not supply three legal moves for a single integer. Compare the exact [Bernstein–Lagarias 2-adic shift conjugacy](https://websites.umich.edu/~lagarias/doc/bernstein.pdf): complete parity coding is not a positive-integer descent theorem. The Collatz slope appears in the universal seam above, but the seam does not transport Collatz orbits.

## The two figurate axes and why five appears in dimension three

In dimension two p is unbounded for regular polygons. The three regular Euclidean tilings satisfy (p−2)(q−2)=4: triangle/hexagon and its dual, and the self-dual square. A convex regular solid requires the strict inequality, leaving five pairs of Schläfli parameters. This is the discrete positive-curvature hinge; it is not a claim that there are only five Fermat primes.

Choose a root vertex of each solid. Triangulate each face not incident to it, then cone each of those triangles to the root. If each face is a p-gon, q faces meet at a vertex, and there are F faces, the number of tetrahedra is a=(F−q)(p−2). This gives a=(1,4,6,15,27) in tetrahedron, octahedron, cube, icosahedron, dodecahedron order. The pointed-simplex counting expansion, in this case, is

    P(n) = T(n) + (V−4) T(n−1) + (a−V+3) T(n−2),
    T(n)=binom(n+2,3), with T(j)=0 for j≤0.

To see the coefficients, the triangulation is a cone over a triangulated boundary disk with V−1 vertices and a triangles. Its disk h-vector is (1,V−4,a−V+3,0) by Euler; coning leaves the numerator unchanged. Counting integer barycentric compositions by their minimal face gives denominator (1−z)^4 for the series with index n−1. Equivalently P(n)=n+(V−2)binom(n,2)+a binom(n,3). This recovers all five polynomial families and says exactly how the face-count axis couples to the simplex-dimension axis. See [Kim and Lee](https://arxiv.org/abs/1206.0511) for the general pointed triangulation framework.

The conjectural issue is additive coverage, not this change of basis. The decomposed tetrahedral terms are tied to the *same index*, so a theorem about free simplex summands cannot be substituted into the polyhedral budget. The literal 13- and 21-term icosahedral/dodecahedral claims are false at 95 and 79; the [proved sharp all-integer replacements](https://arxiv.org/html/2608.08019v1#Thmtheorem1.7) are 15 and 22. The seams give a tool for local repair within a term budget, not a proof of global five-tetrahedral or seven-octahedral coverage. The next concrete target is selecting c,t and a common remainder whose legal representations cover prescribed heights, rather than merely proving another sparse rail.
