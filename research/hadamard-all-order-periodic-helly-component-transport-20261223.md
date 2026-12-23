# All-order additive Helly theorem for periodic Hamming neighborhoods (pass 127)

Directory 000066; operational technology methods excluded; independent extension completing the sequence of [triple](https://github.com/eliottcassidy2000/math/commit/0dc3d082ecc6f1b6e6d8c39a5457dd8be5cd3b84) and [quadruple](https://github.com/eliottcassidy2000/math/commit/404844248bd7d3bb4e2668760f99cf8b755f323d) results. No enumeration.

**Theorem.** For any k>=2 pairwise coprime odd orders 3<=d_1<...<d_k dividing tape length n, and any alphabet with >=2 symbols, let C_d be the words invariant under the order-d cyclic subgroup. For Hamming t-neighborhoods, the identity

    intersection_i N_t(C_{d_i}) = N_t(C_{product_i d_i})

holds for every integer t < H=sum_i(d_i−1)/2, and first fails at t=H. Individual order sizes, number of axes, extra tape blocks and alphabet are unrestricted.

## Upper
On a single CRT product block choose one central root and (d_i−1)/2 points on each coordinate line through it, all marked with one nonzero symbol; elsewhere zero. Weight H+1. Distance to each complete marked coordinate line is H. Distance to the common code is H+1, since the block is majority zero (product >2(H+1)). Thus sharp witness.

## Lower proof

Two axes: [cross-period seam](https://github.com/eliottcassidy2000/math/commit/ed8c12d7a1c3e6a030e212aac94ce4024c333ec3) proves distinct centers outside common subcode are at distance at least d_1+d_2−2. Triangle inequality suffices. A useful weak bound for any subset of axes is half the sum of its two largest orders minus 1: merge those largest first, then merge their product with a smaller order. Each next two-code threshold is larger, so all merges preserve the same t-neighborhood identity below the stated weak bound.

Let k>=3, s=d_k, r=d_(k−1), and assume t<H and W lies in all individual t-neighborhoods but not the common one. Choose B in C_s within t. The s-orbit quotient of B is within floor(2t/s)<=k−1 of each other periodic code: since B is constant in the s-direction, shortest repair to another code is s times the quotient majority repair. The two largest remaining orders are at least 2k−1 and 2k−3; their half-sum minus one is >=2k−3>k−1. Therefore the weak bound puts the quotient of B within b<=k−1 edits of the common quotient code. Apply a separate symbol permutation on each complete product block sending that common symbol to zero. This preserves all periodic codes and Hamming distances. B becomes b named nonzero s-lines; b>=1 since W is not near common. This argument works for any alphabet.

Let A count additions of nonzero sites off B, D count deletions from its support. A+D<=t (nonzero-to-nonzero substitutions only spend extra). W weight is bs−D+A. Since the zero word is common, delta=wt(W)−t>=1, and delta>=bs+2A−2t.

Consider all r-lines whose optimal constant symbol gives strictly greater agreement than zero. Let u be their count (u>=1), h the number of W's surviving nonzero B-points on these lines, and A_r additions on them. A positive line must have more than r/2 nonzero sites; its saving over zero is at most twice nonzero count minus r, even for multiple nonzero symbols. Thus

    delta <= 2A_r+2h−ru,
    A−A_r <= t−bs/2−ru/2+h.

Now retain the actual bipartite graph on b original s-lines and u positive r-lines, with one edge per surviving nonzero intersection. Distinct directions meet at most once; lines in each part are disjoint. With C connected components and cycle rank beta,

    C=b+u−h+beta,
    beta <= (b−1)(u−1).

(The last is the cycle rank of the complete bipartite graph, reached by adding missing edges, which never decreases cycle rank.) Combining with the edit inequality and t<=H−1,

    (A−A_r)+C
      <= sum_{i<=k−2}(d_i−1)/2
         − [(b−1)(s−2)+(u−1)(r−2)]/2 + beta
      <= sum_{i<=k−2}(d_i−1)/2.

The final inequality follows from b<=k−1 and r>=2k−1, giving 2(b−1)<=r−2. This is the only cycle correction required, regardless of how many positive r-lines exist.

**Component ledger transport.** Process the remaining axes in any order. At each stage the selected lines' graph components each lie in a fixed coordinate for every unused direction. Therefore a new-direction line touches at most one point of each component. Pick any positive majority line of direction d, which exists because W saves delta>0 under C_d. If it has J black intersections with the already selected union, it consumes at least (d+1)/2−J previously unaccounted additions. Attach it to J distinct existing components (choose one if a touched point belongs to several); the component count changes by 1−J. Thus

    (unaccounted additions + component count)_new
      <= (old sum) − (d−1)/2.

This holds even if the displayed lower bound on additions is negative. Each chosen component has the stated fixed-unused-coordinate property by construction; a connecting new line varies only along its newly used axis.

The initial bound from the bipartite graph pays exactly all remaining (d−1)/2 prices. After all axes have been used, the ledger is <=0. But unaccounted additions are nonnegative and at least one selected-line component exists. Contradiction. This proves the theorem for all k without needing a strong induction hypothesis.

Examples: 3,5,7,11,13 gives 17; first ten odd primes gives sum of half-legs; any pairwise coprime odd composite choices use the same formula. One actual observation can be close to every periodic chart exactly at the sum of the individual half-axes, strictly larger than the largest pair price when k>=3.

## Reusable abstract structure
The graph correction beta is a cycle-space term; it is bounded by the individual line counts and absorbed by the second-largest coordinate's spare length. Subsequently the conserved quantity is not raw edits but edits PLUS component count. This is the exact missing glue in the all-order proof.

Atlas roots:
- [Convex interval tension / supporting circulation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/convex-interval-tension-supporting-circulation.md): pay named edge defects rather than their projected sums.
- [CRT root-bank nerve](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-root-bank-nerve-ternary-circle-and-helly.md): product of physical cyclic factors rather than pair shadow.
- [Opposite-pair signed Ferrers diagrams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-opposite-pair-partitions-force-signed-ferrers-diagrams.md): maintain rectangle incidence instead of treating overlapping pair counts as independent.

Gauss's asymptotic defect correction similarly keeps actual spare-gap placement; Shannon's finite arithmetic shared-digit correction keeps a register missed by both margins. Here both combine exactly into an all-arity discrete period gluing theorem. It does not assert arithmetic shtuka existence, Collatz termination, or Gilbreath.
