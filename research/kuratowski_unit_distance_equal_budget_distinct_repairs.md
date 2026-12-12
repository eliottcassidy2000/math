# Two nonplanar templates have the same sharp unit-distance budget

This is a geometric extension of the K5/K3,3 distinction in the [reflected staircase session](https://github.com/eliottcassidy2000/math/commit/389c31b39c32e4b436c784b2e8b711db02351918). Place distinct vertices in the Euclidean plane and retain the template edges at distance exactly one. Then **both templates have maximum seven retained edges**, but their extremal deletion patterns differ: delete a three-edge path on four vertices in K5, and delete a two-edge matching in K3,3. Both patterns are unique up to template automorphism.

Two different points have at most two common unit neighbors, by circle intersection. Also K4 is impossible: the only two candidates for a common neighbor of the endpoints of a unit edge are the opposite equilateral completions, and these are √3 apart.

* For K5, at least eight retained edges would leave at most two missing. If two missing edges meet, delete their common vertex to find a K4; if disjoint, the endpoints of either missing edge have all three other vertices as unit neighbors. The case of zero or one missing edge contains K4. For exactly seven, the three missing edges must form one of a triangle, claw, 4-vertex path, or 3-vertex path plus isolated edge, with isolates added where needed. A missing triangle gives two universal vertices and three common neighbors; a missing claw leaves a K4; a missing isolated edge gives three common neighbors of its endpoints. A missing 4-vertex path is realizable: use the origin and four successive vertices of a regular unit hexagon about it. The four outer vertices induce a path, whose complement on four vertices is another path.
* For K3,3, eight or nine retained edges give two vertices in a part with three common neighbors. For seven, the two missing edges cannot meet for the same reason. To realize a matching deletion, put the first part at 0, B+C, B+D and the second part at B,C,D, where B,C,D are distinct unit vectors. Choose B=(1,0), C=(0,1), D=(0,−1). Then 0 is adjacent to B,C,D; B+C is adjacent to B,C but not D; B+D is adjacent to B,D but not C. Any edges within parts are irrelevant because the template has none.

Thus the same scalar capacity conceals different repair spaces: 60 labelled extremal masks for K5 (choose one isolated vertex, then one of 12 unoriented Hamilton paths on the others), and 18 for K3,3 (choose two vertices from each part, then one of two matchings). The earlier cycle ranks 6 and 4 are independent information; knowing the sharp common budget does not recover either rank or the shape of a maximizer. This is a finite unit-distance statement, not a chromatic bound for the plane.


## Exact real image of the discarded-distance read

[Euler's flex chart](https://github.com/eliottcassidy2000/abstract-structures/commit/ace2c54e632225171d1fa41d726be4f431677bfb) identifies the observables as u=|C−D|² and v=B·(C−D). Their exact joint image (with labels fixed and distinct vertices) is
$$
0<u\le 4,\quad |v|\le\sqrt u,\quad v\ne\pm u/2,\quad (u,v)\ne(1,\pm1).
$$
Generic fibers have **exactly two** classes modulo all Euclidean isometries (including reflections); the fiber has one class exactly when u=4 or |v|=√u, at points still in the image.

Indeed choose B=(1,0) and reflect to take C−D=w=(v,√(u−v²)). The midpoint is perpendicular to w with length √(1−u/4), giving the claimed branches. The excluded lines v=±u/2 are exactly where one discarded edge is unit; they also exclude C or D equal to ±B, since an endpoint lies on one of the two lines normal to w at inner product ±u/2. The only remaining possible coincidences are B+C=D or B+D=C, precisely (u,v)=(1,−1) or (1,1). At u=4 the midpoints coincide, and on the horizontal boundary reflection fixing B and w exchanges them. Away from that boundary and u=4, there is no further residual reflection fixing B and w, so each admissible point has two distinct labeled realizations. Thus the two discarded measurements still miss a generic discrete sheet, although they read both continuous parameters.
