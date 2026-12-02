# Divisor cone geodesics and exact Moore geometry obstructions

This extends the [two divisor curvature sites](../tournament_divisor_cubical_curvature_20261202/README.md) and the [centered Moore Pythagorean triples](../moore_zero_set_centered_pythagorean_20261201/README.md). The new results are sharp two-distance distortion bounds in three geometries and a first-homology obstruction to a class of hyperbolic pentagon fillings. These exclude geometric realizations, not the abstract degree-57 graph.

## 1. What the positive divisor curvature actually does

The equilateral triangular link at either \(pq\) or \(pr\) has four angles of \(\pi/3\), giving a cone angle \(4\pi/3\). Near its tip put two sites at radius \(r\) and angular separation \(2\pi/3\) in each of the two sectors. Unfold either sector. Both give a shortest chord of length \(\sqrt3 r\); the route through the tip has length \(2r\), strictly longer by the triangle inequality. Work in a sufficiently small cone neighborhood so a path leaving it cannot compete. This is a local and literal two-geodesic phenomenon. The two lift choices of the tournament fold occur at precisely those two vertices, but a chord is not itself an orientation or a Hamiltonian path. At a flat cone angle \(2\pi\) one gets the ordinary single straight chord; a larger Euclidean cone angle gives nonpositive cone curvature rather than this two-shortest-path effect.

The older primitive triples come from a different triangle: if the centered adjacency eigenvalues of a diameter-two Moore graph are \(r,-s\) with \(s=r+1\), then \(rs=d-1\) and
\[
        (r+s,\ 2rs,\ r^2+s^2)=(\sqrt{4d-3},\,2d-2,\,2d-1).
\]
For \(d=3,7,57\) these are the adjacent-parameter primitive triples \(3,4,5\), \(5,12,13\), \(15,112,113\). This is exactly the earlier centered Seidel identity, not a new occurrence of 15 obtained by matching numerals. The next comparison uses both conjugate roots, not just their difference.

## 2. Sharp edge/nonedge ratios in Euclidean, spherical and hyperbolic space

Let \(G\) be a diameter-two Moore graph of degree \(d\) and order \(n=d^2+1\), and let \(A\) be its adjacency matrix. Use the [Hoffman–Singleton equation](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf) \(A^2+A=(d-1)I+J\), so \(r=(-1+\sqrt{4d-3})/2\), \(s=r+1\), and the two centered eigenvalues are \(r,-s\). Consider placements in which each edge has distance \(a>0\) and each nonedge distance \(b>a\). Ambient dimension is free. Put \(\kappa=s/(s-1)=s/r\).

**Euclidean.** For squared distances \(x=a^2,y=b^2\), double centering gives Gram \((yI+(y-x)A)/2\) on the mean-zero space. Its only restrictive centered eigenvalue is \([sx-(s-1)y]/2\). Hence \(b/a\le\sqrt\kappa\), and equality is realizable by keeping exactly the positive \(r\)-eigenspace. Its dimension is \((s(n-1)-d)/(r+s)\).

**Unit sphere.** Set \(x=1-\cos a,\ y=1-\cos b\). A Gram matrix with these distances is positive semidefinite iff (in addition to the angles being in \([0,\pi]\))
\[
                  y\le\kappa x,\qquad
                  d x+(n-1-d)y\le n.
\]
The first comes from \(-s\), the second from the constant vector. For fixed \(x\), take the largest allowed \(y\). Along \(y=\kappa x\) the ratio \(b/a=\arcsin\sqrt{y/2}/\arcsin\sqrt{x/2}\) increases in \(x\). One proof compares the two integral formulas for arcsine after scaling the integrand: the ratio of the integrands is increasing, so its weighted average over an expanding interval increases. Along the constant-row boundary the numerator decreases and the denominator increases. Thus the largest ratio occurs at the intersection (which has \(y<2\) for the four candidate degrees). It is realized by the centered \(r\)-eigenspace sphere.

**Unit hyperbolic space.** With \(x=\cosh a-1,\ y=\cosh b-1\), the cosine-hyperbolic matrix must have one positive direction and be nonpositive on the orthogonal complement of that direction. Its constant eigenvalue is positive and its mean-zero \(-s\) eigenvalue is \((s-1)y-sx\); the other centered eigenvalue is negative. Thus \(y\le\kappa x\); conversely this signature realizes the distance matrix on the hyperboloid, with all vertices on the same sheet using the positive constant eigenvector. Since \(\sinh t/t\) is strictly increasing, \(b/a<\sqrt\kappa\) at positive scale; the supremum is \(\sqrt\kappa\) as the scale tends to zero.

| Degree | Euclidean maximum (hyperbolic supremum) | Spherical maximum | Centered dimension |
|---:|---:|---:|---:|
| 2 | \(1.618034\) | \(2\) | 2 |
| 3 | \(1.414214\) | \(1.552150\) | 5 |
| 7 | \(1.224745\) | \(1.281990\) | 28 |
| 57, conditional | \(\sqrt{8/7}=1.069045\) | \(1.086776\) | 1729 |

At degree 57 the spherical angles are precisely \(\arccos(7/57)\) and \(\arccos(-1/399)\). A graph wedge would ask for geodesic distances \(a,a,2a\) if the graph metric itself were realized. The regular spherical pentagon does achieve that at degree 2. No higher candidate does, even with unrestricted dimension and a freely chosen scale. The analogy with the \(pq,pr\) cones is that a metric equality about routes is highly restrictive, but this particular obstruction cannot single out degree 57.

## 3. A genuine degree-57 obstruction for acute hyperbolic fillings

Form a two-dimensional polygonal complex by attaching selected regular hyperbolic pentagons along actual simple 5-cycles of a putative degree-57 Moore graph. Assume a common convex interior angle \(\theta<\pi/3\). Impose the [necessary local CAT(-1) link condition](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/bridsonhaefligerx.pdf): each injective link loop has angular length at least \(2\pi\).

The link at each vertex is a graph on its 57 incident directions. Every face corner inserts one link edge of length \(\theta\), so the link must be simple and have girth at least 7. It has at most **116 edges**. In fact if it had at least 117, its average degree \(t\) would satisfy \(t\ge234/57>4.1\). The [Alon–Hoory–Linial irregular Moore bound](https://web.math.princeton.edu/~nalon/PDFS/ahl1.pdf) for girth seven then gives
\[
                  57\ge1+t\bigl(1+(t-1)+(t-1)^2\bigr)>57,
\]
a contradiction. Thus the 3,250 links supply at most \(3,250\cdot116\) corners, or **75,400 pentagons**. The connected original skeleton has cycle rank \(92,625-3,250+1=89,376\). Each two-cell kills at most one first-homology dimension. Consequently the filling has
\[
                              b_1\ \ge\ 13,976
\]
over any field. In particular **no such filling can be simply connected**. This compares a global topological need with a local angular budget, without requiring a choice of embedding or a particular Latin square.

Two controls pin down the limits. First, if one fills *all* Moore pentagons, each root wedge lies on \(d-1\) pentagons: choose a continuation from one wedge tip away from the center and use its unique two-step route to the other tip. The resulting graph links have parallel edges for \(d>2\), already violating the link condition for any convex pentagon angle \(<\pi\). Selecting a subset is essential. Second, if somebody seeks an **orientable closed surface** with the hypothetical degree-57 graph as its skeleton and every face a pentagon, corner counting forces \(37,050\) faces and Euler characteristic \(-52,325\), which is odd and therefore impossible. This surface obstruction neither forbids nonorientable surfaces nor distinguishes degree 57 from all smaller Moore graphs.

What would complete the abstract nonexistence proof is an independent reason that **every** Moore adjacency of degree 57 forces one of the excluded representations, or an analogous budget contradiction on a complex forced by the adjacency. No such implication is established. The useful new screen is precise: a proposed acute hyperbolic pentagon geometry necessarily leaves at least 13,976 independent first-homology classes, so a proof depending on their all being filled cannot work in that geometry.
