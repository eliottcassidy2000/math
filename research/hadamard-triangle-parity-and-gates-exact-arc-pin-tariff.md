# Exact AND-versus-arc-pin tariff for tournament triangle parity

Rotation ledger: 000143's extractor-specific subject was not reviewed as part of this standalone mathematics pass. On 000144, read [intro](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000144-multiplicative-complexity-lower-bound/tex/intro.tex) and the general [affine restriction setup](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000144-multiplicative-complexity-lower-bound/tex/pair.tex). We use only the elementary affine restriction of arithmetic circuits as a pure combinatorial complexity measure on tournaments. This does not extend the source's differential arguments, cryptographic examples, or any cryptographic application.

Given n labeled tournament vertices, pin arbitrary arcs and leave the edges of an undirected graph H as independent binary orientation variables. Consider f=parity of the number of cyclic triples. Write s_i for the component sizes of H (including isolated vertices).

**Theorem 1.** Its exact multiplicative complexity, the minimum AND gates with arbitrary free XOR and constants, is
  A(H)=sum_i floor((s_i-1)/2).
It depends only on component sizes, even though the noisy Fourier mass depends on all cut weights.

Proof. The integer triangle count is C(n,3)-sum_v C(outdegree(v),2). Modulo two the quadratic polar matrix on free arc coordinates is B^T B for the binary vertex-edge incidence matrix B of H. Indeed original directions can change linear or constant terms but not the polar coefficients: two distinct free edges meet at most one vertex; diagonal terms disappear in characteristic two. For each connected component s, im B is the even-sum hyperplane of F2^s, with restricted dot-product radical zero if s odd and spanned by the all-ones vector if s even. Thus the polar rank is 2 floor((s-1)/2), adding across components. A binary quadratic with polar rank 2a has a symplectic basis in which it is a sum of a products of linear coordinates plus an affine term, giving a AND gates. Conversely eliminate AND gates one at a time by restricting one affine incoming wire after earlier gates are affine. A circuit with A AND gates becomes affine on a subspace of codimension at most A. The polar form vanishes on the direction space of that subspace, so its dimension is at most variables-a (maximal isotropic dimension). Hence A>=a. This is a purely algebraic application of affine restriction, not a general circuit lower bound.

## Exact pin budget for each target complexity

Let 0<=a<=floor((n-1)/2), and seek the fewest physically pinned arcs guaranteeing that the resulting triangle-parity function (for any orientation of those pins) needs at most a AND gates. Put s=min(n,2a+2). Then the exact answer is
  C(n,2)-C(s,2)-floor((n-s)/2).
Keep one free clique of size s and disjoint free pairs on its complement; pin every other pair.

Proof. For a fixed component profile, retaining all edges within each connected component maximizes free edges without affecting the rank. A component of size s_i costs c_i=floor((s_i-1)/2); thus s_i<=2c_i+2. If two components each cost at least one, combine their vertices into one component of size min(s_i+s_j,2(c_i+c_j)+2), leaving at most two vertices as a single zero-cost component if necessary. The cost does not increase. The edge count does not decrease because the new larger block has at least the largest original block size and concentrating a fixed number of vertices increases the convex sum of binomial edge counts. Iterating yields at most one positive-cost component. Enlarge this component to size s by transferring vertices from components of size <=2; each transfer gains s_current edges and loses at most one, and the target cost remains <=a. If all components originally cost zero, start with a pair (or singleton when n=1). The final zero-cost components can be paired as much as possible. The construction therefore maximizes free edges, proving the exact tariff.

For one gate saved from the unpinned triangle parity, on odd n>=3 the cheapest cut isolates one vertex and pins n-1 arcs; on even n>=4 it isolates one free pair and pins 2(n-2) arcs. At zero remaining AND gates H may have only singleton and pair components, so the maximum free bank is a matching. Examples:
n=4 needs 1 gate unpinned; to remove it pin 4 and leave a matching.
n=5 original 2 gates; to lower to 1 pin 4; to zero pin 8.
n=27 original 13 gates; first saved gate costs 26 pins.
n=125 original 62 gates; first saved gate costs 124 pins.
Unlike a scalar gate count alone, the minimizing free graph has a literal large clique plus pair-shore geometry.

## Independent replay
Exhausted 33,866 undirected graphs of orders 2..6, calculated their components and edges, and compared the maximum number of free edges under every complexity cap to the closed formula. Maximum counts by increasing a:
n2: [1]; n3: [1,3]; n4: [2,6]; n5: [2,6,10]; n6: [3,7,15]. All matched. Proof specifies every pinned orientation, because the baseline changes only the affine part.

Three archive roots: [charged pinned cactus Fourier factor](https://github.com/eliottcassidy2000/math/commit/7eaa83024d6736ff56f72bf628987ab9c05de7f1), [tribal marked cycle gate repair](https://github.com/eliottcassidy2000/math/blob/main/research/euclid-paley-parity-triangle-dyadic-gate-repair.md), [pinned transitive parity forest budget](https://github.com/eliottcassidy2000/math/commit/da4fd668d618fd112bc3e4cde4f35ca473118d3b). The triangle parity quadratic observer has an exact tradeoff between free physical arcs and symplectic rank; the higher transitive parity layer has a separate recursive degree phenomenon.
