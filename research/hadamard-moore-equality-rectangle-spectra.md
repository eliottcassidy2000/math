# Exact shell spectra at the two degree-57 Moore mass equalities

Conditional throughout. Use the ambient equation A^2+A=56I+J. The two [integral mass equalities](./hadamard-moore-endpoint-minimum-integral-mass.md) force exterior grid shells. This derives more than their degrees.

## Farther equality (mass 50): two covers and a componentwise permutation design

Use the two anticomplete Hoffman–Singleton copies P,Q and the rectangle R=P×Q of their common neighbors. Let Z be the 650 remaining vertices. Write D=A[R], C=A[Z], B=A[R,Z]. By the [equitable quotient](./lagrange-moore-positive-relation-mass-fifty-midpoint-obstruction.md), R is 42-regular, Z is 7-regular, and B has row and column sums 13 and 50.

For any x=(p,q) in R, exactly one R-neighbor occurs in each row indexed by a nonneighbor of p other than p. Indeed if p' is adjacent to p the pair x,p' already meets at p, whereas if p' is nonadjacent and p'≠p the unique common neighbor must be a rectangle vertex in row p'. The same holds for columns. Thus R is a 50-fold graph cover of the complement of each Hoffman–Singleton graph; the pair of covering projections is injective. Each z in Z selects a permutation of the 50 columns against the 50 rows by the same unique-common-neighbor argument. No two such permutations agree at more than one position.

The equations on the blocks are

    B^T B = 56I - C - C² + J,
    DB + BC = J - B,
    D²+D+BB^T+U_P U_P^T+U_Q U_Q^T = 56I+J,

where U_P,U_Q are point-rectangle incidence matrices for the two shores. If C has c connected components, then on 1-perp the kernel of B is exactly the eigenvalue-7 subspace: the other root −8 of the Gram polynomial is outside the spectrum of the 7-regular C. In particular, a component Z_j has
     
    B 1_(Z_j) = (|Z_j|/50) 1_R.

This follows by subtracting (|Z_j|/650)1_Z from its characteristic vector, then using B1=13. Thus every component has size a multiple of 50. Its own permutations cover each cell exactly |Z_j|/50 times, not merely on average. A component of size 50 would itself be Hoffman–Singleton by girth five.

Let lambda run with multiplicity over the eigenvalues of C other than its c copies of 7. The complete spectrum of D is
     
    42 (1), -3 (56), 2 (42), all -1-lambda,
    7 (980), -8 (771+c).

Here constants contribute 42; the two zero-sum row and column spaces contribute the complementary Hoffman–Singleton eigenvalues −3 and 2. B maps nonprincipal C-eigenvectors injectively to the zero-row/column space of R and DB gives eigenvalue −1−lambda there. The remaining space is orthogonal to these three registers and satisfies D²+D=56I, so has eigenvalues 7,−8. Its dimension is 1751+c. Its trace is 692−8c (since trace C=trace D=0), giving the asserted multiplicities. All counts are multisets even if eigenvalues from different registers coincide.

## Nearer equality (mass 57): the Steiner rectangle has a fixed spectrum

Write P,L for points and lines of the projective plane of order seven, R for its 2793 nonincident point-line pairs, and Z for the 343 independent sites. Use the [Steiner footprint](./euler-moore-equality-plane-343-resolution.md): B=A[R,Z] has row sum 7, column sum 57, and every row or column of the marked nonincidence array resolves the sites. Here C=0.

At x=(p,l) in R exactly one neighbor appears in each row p' not incident with l other than p itself. If p' is on l the pair x,p' already meets at l and cannot meet again. If it is not on l and is not p, its only possible common neighbor with x is in R in that row. Similarly distinct allowed columns occur exactly once. In particular D=A[R] is 48-regular. On the zero-sum row and column spaces taken together it acts by

    (f,g) -> (-f-Ng, -g-N^T f),

where N is point-line incidence. These subspaces are independent in R: a sum f(p)+g(l) vanishing on all nonincident pairs has f,g constant, because every two point rows share an allowed line. Since NN^T=7I+J, the two eigenvalues here are −1±sqrt(7), each 56.

The site Gram block is B^TB=56I+J, so the 342 zero-sum site directions inject into R. They have zero row and column sums by the resolutions and eigenvalue −1 by DB=J−B. On the remaining joint orthogonal complement in R the equation is again D²+D=56I. This last space has dimension 2338 and trace 406, giving 1274 copies of 7 and 1064 of −8. Thus the spectrum is exactly

    48 (1), -1+sqrt(7) (56), -1-sqrt(7) (56),
    -1 (342), 7 (1274), -8 (1064).

This is a spectral target for an actual glued equality construction. It does not assert that the Steiner design is affine, that the shell can be built, or that the ambient Moore graph exists.

## Each 50-site component is a new Latin square and a new simultaneous cover

For residual vertices in different components, their corresponding permutations agree in exactly one cell: they are nonadjacent and have no common residual neighbor, so the unique common neighbor is in the rectangle. If a component has 50 vertices, its own permutations partition the rectangle, by the constant cell-multiplicity result above. Label each cell by the particular vertex of that component whose permutation contains it. This is a Latin square (each symbol meets each row and column once). Distinct 50-vertex components give *orthogonal* Latin squares, because the corresponding permutations meet once for each prescribed pair of symbols. If all residual components have size 50, there are 13 mutually orthogonal Latin squares of order 50. No claim is made that such a family satisfying the graph constraints exists.

Moreover each 50-vertex component is Hoffman–Singleton, and the rectangle covers its complement as well. A cell x has exactly one neighbor u in this component. For another vertex v of the component, if v is adjacent to u its common neighbor with x is already u. If v is nonadjacent to u, the common neighbor must be another rectangle cell (no edges between residual components or to the original two shores), and its symbol in this Latin square is v. Thus the Latin-square labels are not arbitrary: adjacency is locally bijective onto the graph of 42 allowed symbols in every such square. In the all-50 case there are 15 mutually orthogonal covering projections in total, and the fixed rectangle spectrum is then 42 (1), −3 (420), 2 (315), 7 (980), −8 (784).

The near-side spectrum was also independently obtained in [Euler's shell proof](./euler-moore-2793-layer-spectrum.md). The far cover and nonconstant spectral transfer were independently obtained in [Littlewood's covering proof](./littlewood-moore-rectangle-two-covers-spectral-transfer.md).
