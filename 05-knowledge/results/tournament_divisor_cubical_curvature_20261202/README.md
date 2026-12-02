# From chord cubes to divisor disks: the two curvature defects

This extends the [divisor–tiling fold](../torsion_24_prime_graphs_20261129/TEN.md), the [36-incidence reflection](../divisor36_collatz_cubic_lift_20261129/README.md), the [cubical metagraph topology](../session170_holonomy_homotopy_20261103/metagraph_topology/NOTE.md), and the [divisor-balanced Chan–Pak targets](../chanpak_ternary_buckets_20261122/DIVISOR-TYPES.md). The new result is that the two exceptional divisor labels \(pq,pr\) are exactly the **positive interior curvature sites** of a natural simplicial disk, and exactly where the elementary chord-swap quotient loses path-height information.

## 1. Prime exponents are a chamber quotient of a Boolean cube

Let \(N=\prod_i p_i^{a_i}>1\) and \(d=\sum_i a_i\). Give each prime \(a_i\) labelled copies. Forget the labels among copies of the same prime by quotienting the Boolean \(d\)-cube by \(\prod_iS_{a_i}\). At a cube corner the surviving coordinates count copies selected; these are the exponents of a divisor of \(N\).

For a geometric version triangulate the cube by its chains of subset corners (the usual [staircase triangulation of an order polytope](https://math.mit.edu/~rstan/pubs/pubfiles/66.pdf)). In each prime block require its coordinates to appear in increasing order. Sorting gives one representative of each orbit and is continuous; the resulting chamber is \(\prod_i\Delta^{a_i}\). Chains of corners in that chamber are exactly chains of divisors. The proper-divisor order complex is the link of the diagonal edge from the empty to the full divisor in this chamber triangulation: a simplex in that link is precisely a chain that does not use either endpoint. The edge runs through the interior if every \(a_i=1\), giving sphere \(S^{d-2}\). Otherwise it lies in the boundary, giving a PL ball of dimension \(d-2\). This uses the standard interior and boundary link property for a PL triangulated convex polytope; the prime case has the empty, \((-1)\)-dimensional link.

For the repo's balance \(F=U+S\), primes contribute to both \(U\) and \(S\), so the equality says that the number of nonsquarefree proper divisors equals the number of proper prime divisors. For a squarefree number this holds only for one prime. Otherwise with \(r\) primes it asks for \(\prod_i(a_i+1)=2^r+r+1\). The first repeated exponent adds at least \(2^{r-1}\) to the squarefree vertex count \(2^r\); \(r\ge4\) is impossible. At \(r=3\) equality forces one exponent 2 and both others 1. At \(r=2\) the required product 7 is impossible with both factors at least 2. At \(r=1\) the exponent is 3. Thus the old balanced triple now has a geometric distinction:
* \(p\): no proper vertices;
* \(p^3\): the one-dimensional chamber link, the interval \(p<p^2\);
* \(p^2qr\): the two-dimensional chamber link, a triangulated disk.

The balance is a vertex-count statement, not an Euler characteristic. For example, in the disk case \(p,q,r\) match the three nonsquarefree proper divisors \(p^2,p^2q,p^2r\), respectively, in a way that preserves the \(q/r\) exchange.

## 2. The disk and its two interior defects

For \(p^2qr\), the starting chamber is \(\Delta^2\times I^2\). Equivalently take the Boolean four-cube and fold the labels of the two copies of \(p\). Its unsubdivided Hasse grid has ranks \(1,3,4,3,1\); its simplicial link includes edges for **all comparable** proper divisors, not only Hasse edges. The link is a disk with
\[
                         (V,E,F_2)=(10,21,12).
\]
The six boundary vertices have \(p\)-exponent 0 or 2; they form the hexagon that is the proper link of the compressed Boolean three-cube. Indeed the only chamber facet containing the diagonal segment deletes the middle vertex of the \(p\) simplex. The four interior vertices are \(p,pq,pr,pqr\), all with \(p\)-exponent 1. The 12 triangular faces are the maximal divisor chains, from ordering the multiset \(p,p,q,r\).

Give each small triangle the same equilateral metric. In units of \(\pi/3\), curvature is \(6-\deg(v)\) at an interior vertex and \(4-\deg(v)\) at a boundary vertex by the angle sum (a boundary vertex of degree \(d\) has \(d-1\) incident triangles). Interior degrees at \(p,pq,pr,pqr\) are \(6,4,4,6\); boundary degrees are 4 except at \(qr,p^2\), which have degree 3. Thus the defect six splits as
\[
         \underbrace{2+2}_{pq,\ pr\ {\rm inside}}
             \quad+\quad \underbrace{1+1}_{qr,\ p^2\ {\rm at\ boundary}} .
\]
This is an exact relative curvature calculation, not a curvature attached to the original Hasse graph or to a continuous arc interpolation.

There are two distinct reflections. Swapping the two Boolean copies of \(p\) gives the chamber quotient above. **After that quotient**, divisor complement combined with \(q/r\) exchange acts by
\((a,b,c)\mapsto(2-a,1-c,1-b)\). Its fixed set in the triangulated disk is one arc:
\[
 \operatorname{mid}(r,p^2r)\ \longrightarrow\ pr\
 \longrightarrow\ \operatorname{mid}(p,pqr)\
 \longrightarrow\ pq\ \longrightarrow\ \operatorname{mid}(q,p^2q).
\]
One can read it from the two invariant vertices, the three edges whose endpoints exchange, and the four invariant triangles (within each, the fixed interval joins the invariant vertex to the midpoint of the swapped edge). This places the two older nine-collision labels on the same reflection axis; the other two curvature defects are exchanged.

## 3. Exactly what the chord cube forgets at those sites

In the five-site marked-path cube, use the inherited chord bits \((x,b,u,c,y,v)\) in the order \((5,1),(4,1),(3,1),(5,2),(4,2),(5,3)\), with the fixed path decreasing. Forget \(x,y\) and count the two \(p\)-copies as \(u+v\); this gives the divisor \(p^{u+v}q^br^c\). To isolate the copy swap, **hold \(x,y\) fixed** and just let \(\sigma\) exchange \(u,v\). The exact count change is
\[
                 H(\sigma t)-H(t)=(u-v)(b-c)(4+2xy).
\]
The replay enumerates all 64 marked orientations and their directed Hamiltonian paths, independently checking this interpolation identity. It says that the swap preserves the scalar count everywhere except the labels with \(u+v=1,b+c=1\), exactly \(pq,pr\), the two positive interior defects. So with the two fixed-tile bits retained, a single extra orientation bit suffices to restore the exact count at these two labels, and no extra bit is needed elsewhere. The disk geometry identifies the same locations as the older equal-nine ambiguity, but equality between the two nines and sensitivity to this particular swap are different tests.

The mean of the two lift counts is not generally a tournament count. For instance masks 6 and 34 over \(pq\) give 5 and 9, whose average is **7**; their average after joining a directed triangle is **21**, from 15 and 27. An actual one-arc witness across the first midpoint uses masks **2 and 34**, which differ only at bit \(v\) and have counts 5 and 9. Hence the two missing values really do occur as midpoints, even when the endpoints are connected by a physical arc reversal (keep the triangle disjoint and joined for 21). The collapsed average is not itself a path count. Other folded pairs have mean 11 or even 12, another reason the fold is not an orientation-independent construction of target heights.

This upgrades the geometric analogy to a testable rule: the cube records editable choices; its staircase chamber records comparabilities of divisor labels; the nonlinear path count forces one extra mark precisely on the two curved interior sites of this board. None of the three may be substituted for the others. Extending the curvature detector to larger marked boards would require an actual analogous fold and a comparison of its defect support; it is not assumed here.
