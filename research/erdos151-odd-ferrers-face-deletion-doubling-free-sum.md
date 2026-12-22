# Odd weighted Ferrers equality polytope: exact deletion/doubling geometry

2026-12-22. Following [the equality cone and defect formula](https://github.com/eliottcassidy2000/math/commit/34bd02406bd70c9b9dbc431030e68aa36fc141a1), [Euler's independent sign test](https://github.com/eliottcassidy2000/math/commit/adb56d565e3000ea118b7c6fc06a0fe80e2c8cb4), and the all-order tariff closure of [Cauchy et al.](https://github.com/eliottcassidy2000/math/commit/6ad0dea0780750627ac2fe9f6288cc020d873549). This is a size-changing dictionary for the local physical repair in #151, not the unrestricted graph theorem.

Let P_n comprise n labelled nonnegative x weights and n+1 labelled nonnegative y weights, with each shore sum 1/2 and min x >= max y. This is exactly the centered odd optimal face. It has two families of canonical atoms:
* A_j (deletion): all x=1/(2n); y_j=0 and all other y=1/(2n), j=1,...,n+1.
* B_i (doubling): all y=1/(2(n+1)); x_i=2/(2(n+1)) and every other x=1/(2(n+1)), i=1,...,n.

## 1. Every decomposition is a one-dimensional fiber

For any point of P_n choose a separator z in [max y,min x]. Automatically 1/(2(n+1)) <= z <= 1/(2n). Define
    alpha_j=2n(z-y_j), beta_i=2(n+1)(x_i-z).
They are nonnegative, and their sums add to 1, by the two shore sums. Substitution gives exactly
    (x,y) = sum_j alpha_j A_j + sum_i beta_i B_i.
Conversely every nonnegative decomposition must have this form: z=sum alpha/(2n)+sum beta/(2(n+1)). Thus the *entire* decomposition fiber is the separator interval. The barycenters of the A and B families coincide at the uniform-shore point. These are the only affine dependence (up to scale) among the 2n+1 atoms, because the two simplices vary in disjoint coordinate subspaces and intersect precisely at that point.

For each n>=2 all atoms are vertices: each A_j uniquely minimizes y_j; each B_i uniquely maximizes x_i (all other x >=1/(2(n+1)) at such a maximum). In n=1 the B atom is the midpoint of the two A endpoints, not a third vertex. Thus the first marked inventory is 3 and the next is 5, with precisely one hidden redundant atom at the first rung. This is an exact 3-to-5 transition in the weighted model, not a proof about the Moore degree transition.

## 2. Face lattice, dual, and volume

Translate the common barycenter to the origin. The deletion simplex has dimension n, the doubling simplex dimension n-1, with orthogonal linear spans (the y and x shores). Hence P_n is their free sum, whose polar is the Cartesian product of their polar simplices. In particular P_2 is a triangular bipyramid with 5 vertices, 9 edges, 6 facets, dual to the triangular prism.

For n>=2 its facets are exactly x_i=y_j, each excluding B_i and A_j and including every other atom. To see this, x_i-y_j=(beta_i/(2(n+1)))+(alpha_j/(2n)), so equality is equivalent to these two coefficients being zero. The other 2n-1 atoms are affinely independent by the unique complete-support dependence. Their hull is a facet. These inequalities define P_n, so no further facets exist. Every proper face is a subset missing at least one atom from each shore, and every such subset is a face by intersecting those facets. For 0<=r<=2n-2 the face numbers are therefore
    f_r=C(2n+1,r+1)-C(n,r-n)-C(n+1,r+1-n),
with out-of-range binomials zero. All proper faces are simplices.

In the natural Euclidean product of the two shore-sum hyperplanes, the A simplex has volume sqrt(n+1)/(n! (2n)^n), the B simplex sqrt(n)/((n-1)! (2(n+1))^(n-1)). The free-sum volume of orthogonal p- and q-dimensional convex bodies containing zero is p!q!/(p+q)! times their product volumes, by integrating the homothetic cross-sections (equivalently the beta integral). Dividing by the full product of the two unconstrained shore simplices gives the exact fraction
    Vol(P_n)/Vol(full shore product) =
      1/[C(2n-1,n) n^n (n+1)^(n-1)].
At n=1 the segment is the full product and the fraction is 1; at n=2 it is 1/36. The volume fraction is the probability for independent uniform simplex weights on the two shores to attain the sharp tariff.

## 3. Exact transport to neighboring even sizes

For a fixed named row order, all weights in P_n have the same permissible maximizing cut (take the last maximum of the ordinary +/-1 shore walk, as in the odd/even deletion identity). Alternatively every prefix-pair difference has the same weak sign as at the uniform-shore profile, so any cut maximizing there still maximizes. Thus the cost is affine on the *whole face*, not merely after averaging.

A_j is literally the even 2n-row equal-weight problem with y_j deleted. B_i is the even (2n+2)-row equal-weight problem with x_i replaced by two adjacent same-sign twins. The extra cut between twins does not improve the minimum, since its cost lies between the two neighboring endpoint costs. Accordingly every odd optimal weighted repair is an exact convex combination of lower- and upper-even repairs on the same named order. The upper-even random order is conditioned on adjacency of the specific twins; one cannot silently apply the unrestricted uniform even tariff there.

This yields a graph-gluing interface: the separator interval is the ONLY freedom in choosing deletion/doubling proportions for a fixed local weight vector. Shared physical row labels still require compatible choices across all columns. Local transport alone does not prove existence of a graph-level simultaneous repair.

## 4. Exact integer-height counts

If both shores instead have common nonnegative integer total N, count labelled nonnegative integer weights with min x>=max y. Set q=min x. Then ceil(N/(n+1))<=q<=floor(N/n). The x choices are compositions of N-nq into n parts with at least one zero:
    C(N-nq+n-1,n-1)-C(N-n(q+1)+n-1,n-1).
For y take deficits q-y_j. Their sum is (n+1)q-N <=q, so they are automatically at most q. Their count is C((n+1)q-N+n,n). Multiplying and summing over q gives an exact lattice-point count (including N=0), without enumerating weights. If all weights must be strictly positive, the first attainable N is n+1, with precisely n solutions (one doubled x and all other entries 1). This distinguishes marked integer scale from real volume.

For N=0,...,10 direct enumeration agrees with the formula:
    n=1: 1,2,3,4,5,6,7,8,9,10,11
    n=2: 1,0,3,2,6,6,12,12,21,22,33
    n=3: 1,0,0,4,3,0,10,12,6,20,30
    n=4: 1,0,0,0,5,4,0,0,15,20,10
The first nontrivial integral scales beyond the midpoint expose precisely the deletion/doubling distinction.

## 5. Historical routes actually inspected

* [March Cayley simplex/cuboid/Dehn face-polynomial trilogy](https://github.com/eliottcassidy2000/math/commit/8696d8e5d74d830d6b8c06aeb3be623c21e90134): a face polynomial provides an exact structural dictionary, and here duality really gives a product of simplices.
* [March tournament insertion/deletion and staircases](https://github.com/eliottcassidy2000/math/commit/e17015115da2f46a7d36c8619f92cfdd768b1d05): preserving the named deleted row matters; the new convex transport cannot discard which twin or deletion was used.
* [July Newton V-polygon small and large branch duality](https://github.com/eliottcassidy2000/math/commit/6aa19cc3fc452d78b3d5fe143192aa30043c9215): two summands may share one invariant while requiring a retained seam. Here the seam is exactly a separator interval and the two simplices are dual size changes.

All these connections are structural. They do not identify the local Ferrers equality polytope with a Moore graph, Newton polygon, or tournament metagraph.
