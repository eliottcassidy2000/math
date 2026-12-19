# Cubic parity, the 3+1 tournament, and the Petersen cut–cycle read

19 December 2026. Interpret the requested e/o symbols as coefficients modulo 2 in i³=a+bi+ci² (so the written e^i is read as ei). “Preserve” below refers to congruence sublattices unless the statement explicitly says real isometry.

## The three solid lattices inside one parity cube

Multiplication by i has companion map T(x,y,z)=(az,x+bz,y+cz). Put U=<111> and W={x+y+z=0} over F₂. In the common scaling inside Z³, the inverse images of 0, W, U are respectively 2Z³ (cube), FCC (rhombic dodecahedron) and BCC (truncated octahedron). See [Cesaroni–Novaga, Voronoi lattice examples](https://cvgmt.sns.it/media/doc/paper/6677/latticepacking.pdf).

- T preserves W exactly when a+b+c=1; these are oee, ooo, eoe, eeo.
- T preserves U exactly when a=1+b=1+c; these are oee and eoo.
- T preserves zero for all eight rules. The unique simultaneous U,W rule is oee. The conditions follow by applying the sum functional, and then by evaluating T on 111.
- Congruence preservation is not a geometric symmetry. The indicated 0/1 lifts with a=0 are singular; ooo is an integral automorphism but its companion columns are not orthogonal. In this companion form an integral Euclidean isometry requires b=c=0 and a=±1. The oee cyclic coordinate permutation really preserves all three Voronoi solids.

On the 27-point stencil {-1,0,1}³, the three lattice masks retain 1, 13, 9 points respectively. The plane x+y+z=0 cuts out the origin and the six permutations of (1,−1,0): an A₂ triangular lattice with hexagonal Voronoi cells. The coordinate plane of Z³ gives the square lattice. Thus triangle and hexagon are Delaunay/Voronoi views of one planar section, versus the square section in a different plane. The stencil is not literally three plane tilings.

## From three named ports to the whole metagraph

Attach a new marked vertex to an old directed triangle. Its three orientation bits form exactly the parity cube. Cyclic rotation fixes 000 and 111 (universal sink/source) and has one orbit each at weights 1 and 2 (both produce the same strong four-vertex class after forgetting the old triangle). The 3+1 is therefore a genuine marked tournament structure. For n old vertices, the all-ones line and the even-weight hyperplane split the n attachment bits iff n is odd; at even n they are nested. This is for the canonical parity observer, not a claim that no named complement can be chosen.

For a stronger all-arc statement, let E be the F₂-space of differences of two labeled tournaments on n vertices. Its coordinates are the unordered pairs. Define ∂(ij)=e_i+e_j, the change in degree parity, and s(x)_(ij)=x_i+x_j, the cut-flip map. Write C=ker∂ and B=im s. Direct summation gives

    ∂s(x)= n x + (sum x)·1.

For odd n, E=C⊕B: the unique cut correction for any even-sum parity change w is s(w). For even n≥4 all cuts change degree parity by either 0 or the all-ones vector, and dim(B∩C)=n−2. In fact there is no S_n-equivariant linear section of ∂ onto the even-sum space for these even n. To see this, a section sends e_i+e_j to a vector fixed by the pair stabilizer; its coefficients have three types, on ij, crossing the pair, or outside the pair. The relation w_ij+w_ik+w_jk=0 tested at ij kills the first coefficient and tested at iℓ (ℓ outside the triple) kills the third. Hence the map is a multiple of s and its boundary vanishes. This is the marked/full-relabeling parity distinction before taking unmarked tournament isomorphism classes.

## Why the transition from 3 to 5 has a Petersen operator

Let A be the adjacency operator on unordered pairs, with edges when the two pairs are disjoint. Over F₂,

    A = J + I + s∂,

where J is the all-ones matrix. The identity follows by checking equal, overlapping and disjoint pairs. At odd n, A kills B (every cut has even size) and on C it is I+J. At n=3 it kills the whole space. At n=5 the disjointness graph is literally Petersen: among the five labels any pair has three disjoint pairs, and two intersecting pairs have a unique common disjoint pair. Since there are ten coordinates, J²=0, so on the six-dimensional C the operator is its own inverse, while its kernel is exactly the four-dimensional cut space B. More generally at odd n the rank is dim C for n=1 mod 4 and dim C−1 for n=3 mod 4 (n≥3), since the all-edge vector is in C. Thus 5 is the first odd labeled size where the disjointness read recovers **every cycle mode** while losing only cuts. This is a specific 3→5 transfer, not a number coincidence.

For diameter two the degree-two Moore case is C5 (the longer odd cycles are degree-two Moore graphs at their corresponding diameters). Petersen is the cubic diameter-two case. Separately, all three Berggren child matrices reduce to I mod 2, so Pythagorean branching preserves the parity sheet rather than generating the Petersen transition. One parent and three offspring give the local four directions, not a degree-two cycle. The shared number 5 with the second Fermat prime does not itself imply an arithmetic construction.

## Square-sum control

Taking 15,16,17,23 as vertices, their induced square-sum graph has no edges; moreover no pair has a common positive neighbor. The latter follows by factoring their difference h=(s−r)(s+r) for a common neighbor, requiring same parity factors and r² bigger than the smaller vertex. Differences among the four are 1,2,6,7,8; the only strictly ordered same-parity positive factor pairs are (1,7) and (2,4), giving r=3 and 1, too small. Thus mod-2 ports alone cannot recover this integer graph. This is a check against incorrectly transferring cut parity as an adjacency criterion.

Archive context: [tournament score shells and the tetrahedral permutohedron](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/05-knowledge/results/camion_busch_gaps_polyhedra_collatz_20261002.md), [the first-42 square-sum port atlas](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/research/first-42-mechanism-atlas-square-sum-collatz-projective.md), [signed hexagonal rails](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/05-knowledge/results/prime_geometry_19_37_signed_rails_20261208.md).
