# Three-site inventory reads can carry every finite abelian torsion group

**Scope.** This is a finite theorem for the crown inventory-marginal read map. It concerns the disconnected *unread complement*, not the two disconnected zero shores in the [four-palette frontier](https://github.com/eliottcassidy2000/math/blob/d2ff8f5c89d171f333697312fc2652709bd716d7/research/gilbreath-crown-both-disconnected-four-palette-all-width.md) or the [many-palette bracket](https://github.com/eliottcassidy2000/math/blob/7f57f95001046afba0dd8e3e6cc433640b357755/research/euler-gilbreath-crown-disconnected-palette-constant-gap.md). No compatibility matrix is edited and there is no claim these masks occur on consecutive-prime tapes.

Let I be the weak compositions of K into m named colors, M the stacked one-color marginals, and A the set of coordinates read. Put U=I\\A. The torsion of coker(Z-read_A | ker M) is, by the [integral anchor reduction](https://github.com/eliottcassidy2000/math/blob/80b5c9333fb4774c33f5e306520d6eb23b5c9f6a/research/euler-gilbreath-disconnected-complement-first-smith-defect.md), the torsion of the additive restriction to U (or its transpose). Equivalently, use generators t and x_{i,k} for each color-level slope and one relation Σ_i Σ_{k≤u_i} x_{i,k}−t=0 for each u in U. The sign of the constant is a choice. The common-slope gauge is a primitive kernel direction and contributes at most a free summand in this redundant presentation. If U consists of squarefree inventories, higher slopes never appear. Thus only the one variable x_i per color and a shared t matter; every unread K-set E imposes Σ_{i∈E}x_i=t. This is fixed-uniformity hypergraph incidence with a single shared column, not the adjacency matrix of the hypergraph.

## One and two sites

Width one is torsion-free. At width two with squarefree unread inventories, put an edge ij for the relation x_i+x_j=t. In each connected component eliminate variables along a spanning tree, so vertices alternate between one representative x and t−x. An odd cycle imposes 2x=t; every other chord either imposes that same relation up to sign or imposes none. If there are b nonbipartite components, the first eliminates t by a unit pivot, and the other b−1 contribute 2(x_i−x_1)=0. The exact torsion is (Z/2)^max(b−1,0). In particular two disjoint triangles give Z/2 but one triangle gives none; a bipartite piece never supplies another torsion factor. This refines the usual graph-incidence parity count for the *shared* right-hand side ([unsigned incidence comparison](https://www.sciencedirect.com/science/article/pii/002437959300173W)). This width-two classification as stated is for squarefree masks.

## Three sites: an integral addition compiler

Take four reference colors a,b,c,d and leave all four triples of these colors unread. Subtracting their relations forces a=b=c=d and then t=3a; all these are unit eliminations. Translate every register by a, so the four references become zero in the constrained part. For any two fresh registers z and z⁻ put {a,z,z⁻} in U, making z⁻=−z. A fresh copy y of x uses {a,y,x⁻}. For distinct input addresses x,y the additional triple {x,y,z⁻} now forces z=x+y. For repeated inputs, use the fresh copy first. All triples name three distinct colors.

For an order n≥2 start with one free signed seed x and read the binary digits of n after the leading one. Double the current register by copying it and using the addition gadget. For a 1 bit, add the seed once more. Every output is made with fresh color names (in particular the doubled output differs from the seed). Finish with {a,b,current}, forcing nx=0. Before that final row, substitution of the unit relations leaves exactly the one unconstrained x, not a rational approximation to x. Thus the final order is exactly n, including its full prime powers. Use disjoint registers for cyclic factors and share only the four reference colors. The result for G=⊕Z/n_i is exactly G as torsion, with no cross-factor relations.

Color and unread-triple count, both identical in this construction:
    
    m = 4 + Σ_i (2 + 3 floor(log2 n_i) + 2(popcount(n_i)−1)).

Conversely let r be the rank of any such squarefree width-three relation matrix on m colors and t. Every row has norm 2. The torsion order divides any nonzero rank-r minor, which by Hadamard is at most 2^r≤2^(m+1). Therefore the color complexity for an arbitrary prescribed nontrivial G is Θ(log |G|), uniformly over finite abelian groups. This is a bound on colors/unread triples of a sparse complement, not on the number of coordinates read, which can grow cubically.

## Replay

An order-three example on the colors 0 through 10:

    012, 013, 023, 123, 045, 056, 078, 468, (0,9,10), (4,7,10), 019.

Use one row per triple, −1 in the t column, and +1 at each non-reference-zero color in the triple. Omit the column for color 0 after translation. This gives an 11×11 matrix of determinant 3; the unit elimination above proves the quotient is cyclic. Direct fraction-free determinant checks over n=2 through 40, and for multi-orders (2,2,3), (3,5,7), (16,19,27,32), give respective absolute determinants 12,105,262656 in the multi-order fixtures. The proof of invariant factors is the unit elimination, not determinant alone.

**Transfer test.** The graph-to-hypergraph jump is exactly the change from parity transport along edges to integral addition along triples. It is a coordinate-read counterpart to the [symmetric adjacency-edit presentation](https://github.com/eliottcassidy2000/math/blob/253125203306caebbe490279a7160a017d8c69b7/research/heraclitus-gilbreath-crown-symmetric-boolean-logarithmic-graph-presentations.md), with different allowed operations. A prime-specific next test is to ask which of the necessary triples can be hidden simultaneously by actual observations after enforcing gap adjacency. Free invention of unread inventories does not address that step.
