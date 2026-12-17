# Every projective plane has the same two hexagon phase mechanisms

[The Heawood calculation](https://github.com/eliottcassidy2000/math/blob/ed481d40dc57358a52904944bdf9135f047c7a03/research/heraclitus-heawood-hexagon-integral-saturation-cut-and-constant.md) is an instance of an all-order theorem. Let a finite projective plane of order q≥2 have v=q²+q+1 points and v lines. Its point–line incidence graph has E=(q+1)v edges, called flags. Write M for the matrix reading the unsigned perimeter of each hexagon.

**Theorem.** For any additive abelian group A, the kernel of M on A-valued flags consists precisely of
```
x_(P,L) = c + α_P + β_L,   3c=0,   2α_P=2β_L=0.
```
The constant c and the cut class of (α,β) are unique. The labels α,β are unique up to a single common shift in A[2]. In particular the integer Smith entries are 1 repeated E−2v+1 times, 2 repeated 2v−2 times, and one 6. The result uses incidence axioms only, not a field coordinatization or a transitive symmetry group.

## Proof

For each point pair i,j, put w_ij = x_(i,ij)+x_(j,ij), where ij denotes their unique line. A noncollinear point triple gives exactly one hexagon, so the kernel condition is w_ij+w_jk+w_ki=0 for each noncollinear triple.

Fix a,b and let f(i)=w_ai−w_bi for i outside {a,b}. In the comparison graph join i,j whenever both triangles aij and bij are noncollinear; the two equations imply f(i)+f(j)=0. Fix c on line ab distinct from a,b. It is joined to every point outside line ab. Among the q² off-line points, any i has at most 2(q−1) forbidden partners (on ai or bi); since q²−1>2(q−1), there is a pair i,j forming a triangle with c. Thus 2f=0 on this connected component. Any remaining point on ab is also joined to every off-line point. This proves 2w_ai=2w_bi for every i outside {a,b}, and therefore all doubled pair values equal a common C. A noncollinear triangle gives 3C=0.

Set c=C; then each r_ij=w_ij−2c is 2-torsion because 2r_ij=C−4C=0. These residual labels sum to zero on every noncollinear triangle. For a collinear triangle, choose one off-line point and sum the three resulting noncollinear triangle equations. The three new edges cancel because they occur twice. Thus r sums to zero on *every* triangle of the complete graph of points. Choosing a base point yields 2-torsion labels α_i with r_ij=α_i+α_j.

For each line L now set u_i=x_(i,L)−c−α_i on its incident points. All distinct pair sums u_i+u_j are zero. There are at least three points on the line, so all u_i coincide with some β_L of order dividing two. This gives the displayed form. Conversely a constant c contributes 6c=0 to a hexagon and each vertex label appears twice. The formula recovers c from 2w, and the only label assignments yielding a zero cut are common shifts, by connectedness.

Take A=Q to see full column rank. Take A=Q/Z to read the torsion kernel: it is (Z/2)^(2v−1) ⊕ Z/3. The stated Smith entries follow. For q=2,3,4,5 the multiplicities of 1 are 8,27,64,125 and those of 2 are 12,24,40,60 respectively. In fact **E−2v+1=q³**: the number of odd invariant factors is exactly the number of points of the affine three-dimensional coordinate box at order q, even when the input plane has no field coordinatization.

## Optimal individual edge reads

Any spanning tree repairs every phase over any additive abelian group A. If all tree flags read zero on a kernel element, then doubling any one edge gives 2c=0, so c=0 as 3c=0. The zero tree reads then force all vertex labels equal. Conversely, if the marked edges are disconnected, a cut between components gives a nonzero hidden assignment over F₂. Therefore the minimum universal bank has exactly 2v−1 flags, and the minimal banks are precisely the spanning trees. This extends the [Heawood repair](https://github.com/eliottcassidy2000/math/blob/ed8b33591407fb429bf2c09a7accaa7a80a1ebe0/research/heawood-petersen-integral-perimeter-lattices.md) without a modulus-by-modulus audit.

## Structural dictionary

Hexagon lengths pass through point-pair weights, in the same way a triangle bank on a tournament passes through named edge data. In characteristic two the reversal of an edge has the same sign and the residual ambiguity is a cut. The additional factor of three is not another cut, but a global constant read six times on each hexagon. This generalizes the finite readout model used in the triangle-deficit discussion; it does not provide cancellation of the arithmetic signs in that problem.
