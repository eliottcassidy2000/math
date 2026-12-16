# The all-affected 30-matching Moore profile is impossible

**Conditional result.** On a hypothetical degree-57 diameter-two Moore graph, mark any balanced halves in all branches at a root. At least **31** branch matchings must mix. The [clean-branch proof](moore57-thirty-mixed-links-cannot-have-clean-branch.md) handles a clean branch; the argument here removes the last 30-link case, where all 57 branches participate. This does not settle existence.

Use the [compression and leakage notation](https://github.com/eliottcassidy2000/math/blob/2d5e9bdebe5c99ccbc793dd37ca6872ba433848a/research/moore57-balanced-half-fibers-at-least-thirty-mixed.md): A is the symmetric 57-by-57 compression on the marked sign lines, with zero diagonal and entries in [-1,1], equal to ±1 on clean links. L is the off-line leakage and G=L*L=56I−A−A². A and G commute. On a mixed edge, the squared leakage contributed at each endpoint is 1−A_ij²>0.

## Isolated pairs pin a common leakage eigenvalue

Assume all 57 branches have positive mixed degree and there are 30 mixed links. The total degree excess above one is three. The graph consists of isolated pairs and a special subgraph S, of one of these types:

1. One tree on five vertices, or one triangle.
2. One tree on four vertices and one three-vertex path.
3. Three three-vertex paths.

Indeed a tree component on v vertices spends v−2 excess, and a cyclic component spends at least v, so a cyclic one must be exactly a triangle.

An isolated-pair branch i has only its diagonal entry G_ii, since no other mixed star shares its sole mixed neighbor. Commutation and the clean links between any two distinct isolated pairs force these diagonal entries to be a common value g>0. The perpendicular eigenspaces of G to its g-eigenspace are then all supported in S. The restriction of A to each such G-eigenspace is symmetric and has a basis of eigenvectors. For a unit eigenvector supported on s sites, its eigenvalue lambda has |lambda|≤s−1 (bound the compressed principal matrix by its row sums). Its G-eigenvalue is 56−lambda−lambda². In addition ||L|| is at most the maximum mixed degree: each nonzero block has norm ≤1, and Cauchy–Schwarz on its support gives ||Lx||² ≤ Delta²||x||². Thus ||G||≤Delta².

## One special component

Here s≤5 and Delta≤4, so any eigenvalue of A on the complement of the g-eigenspace would satisfy |lambda|≤4, and 56−lambda−lambda²≥36>16. Thus G=gI. In the tree case, a leaf's mixed edge has leakage g; the adjacent vertex has at least one other mixed edge and hence leakage strictly above g, contradiction.

In the triangle case, its three edge leakages must all be g/2. The other edges have leakage g. If e and e' are their respective exchange counts minimized over the two choices of color orientation, then 1≤e,e'≤14 and e(28−e)=2e'(28−e'). With u=14−e, v=14−e', this means 2v²−u²=196; testing v=10,11,12,13 gives only (u,v)=(2,10). So g=48/49. Now A satisfies A²+A=(56−48/49)I. The discriminant 10833/49 is not a rational square. Since A is rational on an odd-dimensional space, this irreducible rational quadratic cannot annihilate it (extend scalar multiplication to the quadratic field, or use equal conjugate multiplicities). This excludes the triangle as well.

## A three-vertex path produces a kernel

Let a,z,b be a path component. Write x,y>0 for the leakages on its two edges. Its center z has no off-diagonal G entry, and its diagonal is x+y. Comparing commutation with an isolated-pair branch gives x+y=g. The endpoint G block has diagonals x,y and trace g; the isolated-pair branch has clean signs (±1,±1) on the endpoints and its coupling row is a g-eigenvector of that block. The other eigenvalue is therefore zero. Its kernel is a single line on the two endpoints, given by a unit word with equal absolute coordinates.

In case 2, all G-kernel vectors are supported on at most the seven special branches, so |lambda|≤6 for an A eigenvector there. But G=0 requires lambda=7 or −8. In case 3 the entire G-kernel consists of the three unit endpoint contrasts, one per path. In this orthonormal basis the induced A matrix has diagonal magnitude one (the endpoint-to-endpoint link is clean) and off-diagonal magnitudes at most two (the sum of four signed entries each divided by two). Its absolute row sums are at most five, again excluding 7 and −8. This removes the two remaining shapes.

The path computation uses the same marked support as the [29-link trace argument](https://github.com/eliottcassidy2000/math/blob/2d5e9bdebe5c99ccbc793dd37ca6872ba433848a/research/moore57-balanced-half-fibers-at-least-thirty-mixed.md), but separates the new cases by the eigenvalue budget of their small special subgraphs.
