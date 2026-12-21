# Seven thin labels: the pentagonal bipyramid benchmark

The [prism and cube theorem](https://github.com/eliottcassidy2000/math/blob/c2478b9c073c8e0d1b82a278c3f262e7323e04e6/research/gilbreath-thin-shore-five-six-label-prism-cube-sharp-torsion.md) reduces the seven-label upper problem to weighted trees on at most 15 label edges and realizes planar dual Laplacians by alternating face labels along even primal routes. Here is an exact next benchmark, using the pentagonal prism as primal and the pentagonal bipyramid as dual. No claim of global optimality or cyclicity is made.

For total route weight S, let each of the ten spoke edges have weight a and each of the five rim edges weight b. There is no joining edge between the two apices. Averaging the reduced Laplacian under the automorphism group increases its log determinant, so this parametrizes an optimum over *all* assignments of weights on this label graph.

The two eigenvalues on vectors constant around the rim are 5a (antisymmetric apices) and 7a (the apices versus the rim). On the four nonconstant rim modes the eigenvalues are 2a+bλ, where λ=(5±√5)/2 each occurs twice (these are the nonzero Laplacian eigenvalues of the pentagon). The weighted tree polynomial is therefore
```
τ = 5a²(4a²+10ab+5b²)².
```
With x=5b/S and S=10a+5b this reduces to
```
τ/S⁶ = (1+2x−2x²−x³)²/12500.
```
The nonnegative cubic is uniquely maximal on [0,1] at x=(√10−2)/3. The optimal spoke-to-rim ratio is a/b=(√10+1)/6. In particular equal weights are not optimal. At the maximizing value the cubic is (20√10−25)/27.

Take integer weights approaching that fixed ratio, and subdivide the primal edges into even routes of corresponding lengths twice their weights. The planar face construction in the linked note produces the reduced dual Laplacian exactly. The total palette has size m=2S+2: the expanded bipartite prism has 10+2S−15 vertices, plus seven thin labels. Thus an actually attained leading torsion order is
```
((20√10−25)/27)² m⁶/800000 + O(m⁵).
```
The integer weight rounding costs at most O(m⁵) in the determinant polynomial. For comparison the universal trace bound on any seven-label graph, from the six nonzero eigenvalues summing to 2S, is τ≤S⁶/(7·3⁶); it gives an upper constant 1/(64·7·3⁶) in m. Resolving the remaining gap requires comparing against other 15-edge label graphs, not only comparing prism route weights.

This concerns a finite unread-mask model, not prime adjacency.
