# Two-sided binary boards: multiplication, radius-two uniqueness, and metagraph memory

## What the two tilings encode

A binary \(n\times n\) matrix is a relation on the labeled vertices. At each unordered off-diagonal pair, read the upper and reflected lower tiles together. There are four possible readings: no arrow, one of the two directions, or both directions. The diagonal is an independent loop bit. A tournament is exactly the slice where the tiles in each pair are complementary and the diagonal is zero, or \(A+A^{\mathsf T}=J-I\). The fixed-path tiling model further pins \(n-1\) of those complementary pairs. This is a literal binary superset of the earlier [signed metagraph boards](../metagraph_black_line_bundles_20261201/README.md).

The user's multiplication operation is the gluing map \(((i,j),(j,k))\mapsto(i,k)\), not a map from a single endpoint pair to another without a middle label. Over the integers, \(AB\) counts the glue labels \(j\) for each endpoint pair. Over the Boolean semiring it tests existence; over \(\mathbb F_2\) it tests parity. These are different observations. A matrix power counts walks (including repeated vertices), not Hamiltonian paths. A loop on the board permits a stay at the same fine vertex; a loop in a quotient may instead join two distinct fine states that look alike.

### One block of a tournament square can do a general product

Partition \(3n\) vertices into \(X,Y,Z\), each of size \(n\). Place \(A\) from \(X\) to \(Y\) and \(B\) from \(Y\) to \(Z\). In the opposite blocks put the complementary transposes, and orient every \(Z\)-to-\(X\) pair from \(Z\) to \(X\). Fill within the three parts by any fixed tournaments. Denote the result by \(M\). The direct \(X,Z\) block is zero; neither \(X\) nor \(Z\) can mediate a two-step \(X\)-to-\(Z\) path. Therefore
\[
(M^2)_{XZ}=AB.
\]
For binary inputs this is a literal tournament. Over any field, allowing weights \(M_{ij}+M_{ji}=1\) gives the same identity for arbitrary field inputs. Such weighted squaring, even a single cross block, has the **same formal arithmetic exponent as matrix multiplication**. The lower comparison is by this \(3n\)-vertex embedding (quadratic setup); the upper comparison is by calling multiplication. Thus the [November 24 preprint reporting \(\omega_F=9/4\)](https://github.com/openai/math/blob/main/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/intro.tex) would transfer directly to the weighted problem under its formal arithmetic-circuit convention. It is not a lower bound for algorithms promised Boolean inputs, semiring products, or for computing the tournament Hamiltonian-path spectrum. The block identity itself is unconditional.

### When all the glue labels would be unique

The undirected Moore identity \(A^2+A-(d-1)I=J\) allocates one direct-or-two-step witness per distinct endpoint pair. The diagonal subtracts the necessary backtracking walks. In the loop/missing-arrow superset there is a sharp contrast: **the directed identity \(A^2+A+I=J\) over the integers forces the one-point empty board or the directed triangle.**

In fact its diagonal forbids loops and reciprocal arrows. The identity implies \(AJ=JA\), so all row and column sums are one number \(d\); then \(n=1+d+d^2\). On the common complement to the all-ones vector the eigenvalues are the primitive cube roots, with equal multiplicities by reality. Thus the trace of \(A\) is \(d-(n-1)/2\); it is zero by the diagonal, so \(d^2+d=2d\), proving \(d=0,1\). The same obstruction applies if a binary \(n=1+d+d^2\) matrix of maximum row sum \(d\) satisfies the directed identity only mod 2: every entry of \(I+A+A^2\) is then odd and at least one, while each row sum is at most \(1+d+d^2\). Thus the mod-2 identity upgrades to the integer one. This is about the directed unique-glue law, not an obstruction to the undirected degree-57 identity.

## Why a power of the metagraph is not a power of the flip

On the fine set of fixed-path tilings, let \(F\) be the permutation matrix for tile complement, so \(F=F^{\mathsf T}\) and \(F^2=I\). Let \(U\) have the normalized indicator vector of each isomorphism class as one column; \(P=UU^{\mathsf T}\) averages within each class. The class-level symmetric normalized adjacency is \(B=U^{\mathsf T}FU\). Then
\[
I-B^2=D^{\mathsf T}D,\qquad D=(I-P)FU.
\]
The equality follows by inserting \(P+(I-P)\) between the two fine flips. The positive-semidefinite defect has a concrete meaning: the middle class averaging forgets which presentation arrived, then permits a new choice. At order four the transitive tiling flips into one member of the strong five-tiling class. Two fine flips return with certainty; using the quotient and choosing a new tiling uniformly at the middle class returns with probability \(1/5\).

There are two distinct exact ways to retain the missing state.

1. **Deterministic pair memory.** Store \((C(t),C(\phi t))\), where \(C\) is the original class map. The next operation just swaps the pair. This is the coarsest refinement of the class observer stable under the flip: any finer state description that gives both the present class and its next class must already distinguish these ordered pairs. Axis reflection acts on them by taking converse at both ends. To retain line color too, tag by whether axis reflection fixes the tiling; this bit is unchanged by complement. This memory is about exact deterministic observations, not a Hamiltonian-path bijection on distinct states.

2. **Minimal linear memory.** Keep the class-indicator subspace plus its image under \(F\). Their sum is invariant because \(F^2=I\), and every invariant extension of the original observation space must contain it. Its dimension is \(k+\mathrm{rank}(I-B^2)\), where \(k\) is the number of classes. The extra dimension is necessary even in an abstract symmetric-involution dilation, since the off-diagonal coupling to the new space has Gram matrix \(I-B^2\). All class-to-class moments \(U^{\mathsf T}F^jU\), not just the first, now come from a single exact linear operator.

The defect rank has an elementary graph formula. In the support of the complement quotient (blue and black, with loops), let \(c\) count connected components and \(b\) count bipartite components. \(B\) is similar to the stochastic adjacency obtained by dividing by the number of tilings at a vertex. Its \(+1\) eigenspace is constant per component, by the averaging maximum principle; a \(-1\) eigenvector has opposite signs of equal magnitude across edges, so exists in exactly the bipartite components, with a loop ruling it out. Thus the minimal linear dimension is exactly \(2k-c-b\).

| Order | Tournament classes | Deterministic pair states | Minimal linear dimension |
|---:|---:|---:|---:|
| 3 | 2 | 2 | 2 |
| 4 | 4 | 7 | 7 |
| 5 | 12 | 50 | 23 |
| 6 | 56 | 732 | 111 |
| 7 | 456 | 24,654 | 911 |
| 8 | 6,880 | 1,821,889 | 13,759 |

The replay enumerates these orders exactly. All listed support graphs are connected; only order three is bipartite. At order eight preserving blue/black as well would use 1,822,204 deterministic states. No all-orders connectivity assertion follows. The linear economy is possible precisely because it preserves *moments*, not a deterministic next class for each actual presentation. That distinction is essential if fast arithmetic multiplication is used on metagraph data: speed cannot repair an observer that already erased the middle tile.
