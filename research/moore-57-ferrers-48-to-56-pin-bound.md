# A hypothetical degree-57 Moore guard would need 48 to 56 pins

The [Petersen/Hoffman–Singleton lasting pin cost](https://github.com/eliottcassidy2000/math/blob/4395e030d2fc659c5190bf8a02b946d8abfb22e2/research/moore-seven-hoffman-singleton-ferrers-exact-six-pin-repair.md) rises from two to six. For a hypothetical degree-57 diameter-two Moore graph, every mixed repair needs **at least 48 pins**, and **56 moved pins suffice**. No graph enumeration, vertex-transitivity assumption, or existence claim is used.

The guard criterion only needs the following directions, as in the [hereditary balance proof](https://github.com/eliottcassidy2000/math/blob/372b5e2302452fd86cab0cd68c2914bd5361da43/research/ferrers-sheet-balance-from-cycle-and-feedback-guards.md): a surviving induced hexagon can be exposed by future unchanged pins, and a surviving forest gives lasting balance. Since the original graph has girth five, all hexagons are induced.

## A hexagon-free remainder has at most 917 vertices

Write m for its order and a for its mean degree. Nonbacktracking paths of length three from a fixed vertex have distinct endpoints: two distinct such paths with the same endpoints and disjoint interiors form a hexagon, while intersecting interiors give a triangle or square. Those paths also cannot end back at the root or at one of its neighbors. Thus if the minimum degree is at least two, then

    m >= 1+a+a(a-1)^2.                                             (1)

For the irregular path count, start on a uniform directed edge, make two moves by choosing uniformly among continuations not backtracking, and take entropy. Uniform oriented-edge measure is stationary, and the logarithm of the number of resulting paths is at least log(ma)+2 E log(deg(V)-1), with the endpoint V sampled by degree. Jensen for x log(x-1), convex for x>=2, makes the expectation at least log(a-1). This is the short nonreturning-walk argument of [Alon–Hoory–Linial](https://www.math.tau.ac.il/~nogaa/PDFS/ahl1.pdf), applied here without assuming pentagons absent.

For the adjacency matrix A of the Moore graph, A^2=56I−A+J, so the eigenvalues off the constant space are 7 and −8. Subtract the constant component from the indicator of the remainder and apply the Rayleigh lower bound. This gives a>=65m/3250−8=m/50−8. For m>=918 this lower bound is >10. At m=918, the right-hand side of (1) at a=m/50−8 is >918. The derivative with respect to m is (3a^2−4a+2)/50>1 thereafter, so no larger m can work. The minimum-degree hypothesis for this argument holds in all cases used below.

## The overlaps actually make the obstruction stronger

With budget B, let k moved (independent) vertices delete their closed neighborhoods and let s=B−k unchanged vertices delete additional sites. A surviving vertex can see at most one neighbor in each moved star: two would form a square with the center. It can likewise lose at most one neighbor per unchanged pin. Hence its degree is at least delta=57−B.

For each vertex w outside the moved set, let t_w count its moved neighbors. Define D=sum_(t_w>0)(t_w−1). The moved stars overlap pairwise, since moved vertices are nonadjacent and have a unique common neighbor. Adding the k stars one by one gives D>=k−1. A vertex w with t_w>=2 has at least delta surviving neighbors. Exactly t_w of its neighbors are moved. None of those t_w centers can block any of its other neighbors, since that would form a triangle. Each of the other k−t_w centers blocks at most one neighbor of w, by uniqueness of a common neighbor, and the unchanged pins delete at most s more. This proves the bound.

Each survivor has exactly k incidences with the moved neighborhoods among its neighbors, one per center by the diameter-two property. A neighbor w with t_w>1 was counted t_w times even though it is only one deletion. Summing these returned degrees across surviving vertices yields

    a >= delta + delta*D/m.

With B<=47 one may pad to B=47 by unchanged pins, or use the same bounds with fewer. Equation (1) requires m<=917. To delete at least 2333 vertices needs k>=41 even with the crude union bound 58k+s<=57k+47. Hence D>=40, delta>=10, and a>=10+400/917. The right-hand side of (1) is then >940, a contradiction. Accordingly 47 pins never suffice.

## The pencil gives an upper witness

At a root v, move every neighbor but one, say u. The moved vertices are pairwise nonadjacent. The remaining vertices are u and the 56 vertices on its branch at distance two from v: a vertex in a branch has a unique neighbor in the first layer, and no edges within its own branch. They form a star, so 56 moves suffice. In this *same rooted pencil*, omitting two centers instead of one leaves their branches joined by a perfect matching, because a vertex has exactly one neighbor on each other branch (girth five gives at most one and degree gives equality). The two surviving centers and any two matched pairs give a hexagon. Omitting additional centers retains this obstruction. Thus 56 is sharp among moved-only subpencils, not necessarily among arbitrary mixed placements.
