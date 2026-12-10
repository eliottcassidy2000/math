# Every balanced Petersen chart is smooth in odd characteristic

[Euler's symplectic tangent criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796879517810399) reduces smoothness to excluding one extra compatible point-line lift. For Petersen that exclusion is universal, not restricted to the [fifth-root chart](https://github.com/eliottcassidy2000/math/commit/f7f02c3dc67941c2d3df05eee851334e557dc074). Over any field of characteristic different from two, **every balanced labeling with ten distinct labels is smooth of dimension seven**. Over a DVR with odd finite residue field of order Q, at every such balanced residue point the fraction of label lifts balanced mod pi^h is Q^(-3(h-1)).

## From a tangent to a tetrahedral chart

Index vertices by two-element subsets ij of {1,2,3,4,5}, with adjacency disjointness. For a balanced label vector a, let T be its primitive nonzero alternating stress. A possible extra tangent is a vector b in ker T for which a_i b_j-a_j b_i is exact on edges. Choose a potential Y with
```
Y_j-Y_i=a_i b_j-a_j b_i
```
for each edge, and form projective points p_i=[1:a_i:b_i:Y_i]. These are distinct. Adjacent points are orthogonal for the nondegenerate alternating form
```
omega(p_i,p_j)=Y_j-Y_i-a_i b_j+a_j b_i.
```
At each vertex the three incident stress coefficients are all nonzero. They sum to zero and annihilate the neighbor labels a and b. Multiplying the edge equation by the same coefficients shows they annihilate Y too. Thus the three neighbor points are collinear. In edge coordinates ij on five labels, this says that for every triple i,j,k the three points p_ij,p_jk,p_ki are collinear: they are the neighbors of the complementary two-element subset.

We now rule out a projectively three-dimensional realization with these additional orthogonality conditions. The four points p_i5 span all ten, since any p_ij lies on the line through p_i5 and p_j5. If the whole configuration spans dimension four as a vector space, choose representatives u_i of p_i5 as a basis. Then p_ij=[u_i-r_ij u_j] with both coefficients nonzero. Collinearity on each triangle of indices 1,2,3,4 implies r_ij r_jk r_ki=1. Rescale the four basis vectors to obtain p_ij=[u_i-u_j]. For distinct i,j,k in {1,2,3,4}, disjointness of the pairs i5 and jk requires
```
omega(u_i,u_j)=omega(u_i,u_k).
```
For every row i the three off-diagonal entries are therefore equal to one c_i. Alternation forces c_i=-c_j for all different i,j. Using three indices gives 2c_i=0, so every c_i=0 in odd characteristic. This would make omega identically zero on the basis, a contradiction.

## The planar case collapses to a line

If the span has vector dimension three, the restricted alternating form has a one-dimensional radical: its rank is even and a three-dimensional subspace in a symplectic four-space cannot be isotropic. At most one of the ten projective points is the radical point. Outside it, adjacent points project to proportional lines in the two-dimensional symplectic quotient, by their orthogonality. Removing one vertex leaves Petersen connected: in its two-pentagon presentation each rail remains connected after removing a single vertex, and still has spokes joining the rails. Hence all nonradical points lift from the same quotient line, and their span together with the radical has dimension at most two. This contradicts the three-dimensional hypothesis.

Thus all marked points lie on one projective line. Their first coordinate is one and their a-coordinates are distinct, so b is an affine function of a. Conversely b=1 and b=a always meet the tangent criterion. There are exactly two compatible kernel directions, regardless of the nullity of the stress matrix itself.

## Smoothness and integral lift count

For a connected cubic graph on N vertices the stress-flow space has dimension N/2+1; normalize one nonzero stress coordinate to remove its scale. The incidence equations T a=0 take values in the rank-(N-2) bundle orthogonal to both 1 and a. Their tangent cokernel in that bundle is precisely the space of compatible kernel directions modulo span{1,a}: pair a variation delta T against b and use that annihilating all circulations is equivalent to an exact edge form. The calculation above makes this cokernel zero on every distinct balanced Petersen chart. For N=10 the normalized incidence has 15 coordinates with 8 locally independent equations, giving dimension 7. The label chart is locally isomorphic to the incidence chart: the normalized T is a regular function of the labels on the balanced locus by the unit cubic stress transport. The same unit-Jacobian argument holds over a DVR at any such residue chart, so each balanced point lifts through each further digit with Q^7 choices out of Q^10.

This is a genuine use of the five-label/two-subset geometry: independent data from the ten marked vertices are constrained by the same triangle relations of the tetrahedral chart. It is not a claim about the existence of the degree-57 Moore graph or about all cubic graphs.
