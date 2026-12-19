# Cubic parity, three Voronoi solids, and the four balanced tournament fibres

Use the [archived tournament score shells and tetrahedral duality](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/05-knowledge/results/camion_busch_gaps_polyhedra_collatz_20261002.md), the [square-sum named paths](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/research/littlewood-square-sum-three-paths-leaf-switch-selberg-unique-16-9-bridge.md), and the [Gaussian two-rail Moore transition](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/05-knowledge/results/fermat_orientation_cubic_moore_transition_20261209.md).

## What the cubic preserves

Read the symbol i as a basis generator with i³=a+bi+ci²; the companion map in coordinates (1,i,i²) is (x,y,z)↦(az,x+bz,y+cz). In coefficient order (a,b,c), e/o refers to parity. Using the [standard Voronoi lattices](https://cvgmt.sns.it/media/doc/paper/6677/latticepacking.pdf#page=4):
- The simple cubic lattice Z³ is mapped into itself for every integer triple (a,b,c).
- FCC, the even-coordinate-sum lattice, is invariant exactly when a+b+c is odd: OEE, OOO, EOE, EEO. Its Voronoi solid is the rhombic dodecahedron.
- The scaled BCC lattice of three equal coordinate parities is invariant exactly when a,1+b,1+c agree mod 2, giving OEE, EOO. Its Voronoi solid is the truncated octahedron.

Thus OEE is the only shared parity *lattice* rule. This is a lattice endomorphism test, not a Euclidean symmetry test: for example EOO sends the odd BCC coset to zero mod 2. A companion preserves any of the three actual centered Euclidean solids only if b=c=0 and a=±1. Indeed each vertex covariance is a positive scalar multiple of the identity by coordinate permutation and sign symmetry, so a linear symmetry must be orthogonal. The first two companion columns are unit axes, which forces the third to be a signed third axis.

## Lift from parity to 64 named tournaments

For outdegrees s_i on a labeled K4 put u=(s1+s2−3,s1+s3−3,s1+s4−3) in the centered score space. This is an isometry on the centered real hyperplane, since Σ(s_i−3/2)=0, and it maps the root lattice of score differences to FCC. The three score-shell coordinate sets are:
- permutations of (±1,0,0): 6 vectors, 4 tournaments each, Hamilton-path count 5;
- (±1,±1,±1): 8 vectors, 2 tournaments each, Hamilton-path count 3;
- signed permutations of (2,1,0): 24 vectors, 1 tournament each, Hamilton-path count 1.

In particular Σu=2s1−3 is odd. The entire score set lies in the odd FCC translate. Its four parity classes are the three singletons 100,010,001 and the distinguished 111. All four have exactly 16 labeled orientations. Each singleton has 8 transitive and 8 strong orientations; 111 has all 16 three-cycle-plus-source/sink orientations. Coordinate cycling gives the literal 3+1 action: OEE cycles the singleton classes and fixes 111. OOO instead acts as 100→010→001→111→100. It preserves the FCC address but cannot lift to a Hamilton-path-count-preserving relabeling of tournaments. EOE and EEO collapse the four phase classes to two. An independent exact enumeration of all 64 orientations confirms each count and the phase maps.

Every arc reversal adds one of the twelve vectors with two nonzero entries ±1. Each of the three nonzero even-parity differences comes from exactly two of the six arc choices at every orientation, so the single-arc quotient is K4 with multiplicity two on each pair. The four equal-sized *parity fibres* are not the four unlabelled tournament types or the archival 1,1,1,5 tiling fibres.

On n labeled vertices the outdegree parity vector is a translate of the image of the binary incidence map of K_n. This image is the even-sum space (a star already spans it), so each parity vector has exactly 2^(binom(n,2)−n+1) orientations. Converse is x→x+(n−1)·1 mod 2 on this parity vector: it fixes each named phase for odd n, and pairs distinct phases for even n. For n=4, identifying the paired degree phases gives exactly the four u-classes above. This is a genuine odd/even metagraph effect before one takes any unlabelled quotient.

## The geometric transfers and their boundaries

The signed 3³ box {−1,0,1}³ partitions by the number of odd entries into 1,6,12,8 points. FCC retains the center and the 12 roots; BCC retains the center and the 8 corners. The omitted six axial points are precisely the inner tournament score shell, while the eight corners are the cycle-plus-marked-vertex shell. The diagonal plane x+y+z=0 contains the triangular A2 lattice, whose Voronoi tiling is hexagonal; a coordinate plane of Z³ gives the square tiling. So square, triangular and hexagonal pictures occur in one coordinate system, but primal and dual tilings are different objects. The 27 signed box is not the field F27, and parity does not descend through reduction mod 3.

The degree-two odd cycles and the third edge of Petersen connect by a different exact marked move: take two p-rings with step sizes 1 and r and add corresponding spokes, r²=−1 mod p. For primes p in this construction, p≥5; cubic diameter two requires 2p≤10 by the Moore bound, so p=5, yielding Petersen. This is a geometric selection at degree three, not a restriction on later Fermat primes. A Berggren parent plus three children is another 3+1 count, but the parent is distinguished by arithmetic descent here, not by the score-parity invariant.

The square-sum analogue keeps the *edge mark*. A step x↦m²−x flips parity exactly for odd m. For example 15 joins 1 on the even-square 16 lane and 10 on the odd-square 25 lane; 16→9 and 17→8 flip on the latter. At 23 the two available neighbors in the size-23 graph are 2 and 13, giving one flip (sum 25) and one preserve (sum 36). These are exact parity ports, not identifications of the square-sum graph with the tournament quotient.
