# Exact sensitivity spectrum at the transitive tournament boundary (directory 151)

[Source introduction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000151-majority-superquadratic-formulas/README.md) motivates formula size via positive/negative neighbors, in the Khrapchenko tradition. This note addresses the different predicate of tournament transitivity, not the source's majority lower bound.

Let T be the Boolean indicator that a labeled tournament on n≥3 vertices is transitive, N=binom(n,2) independent orientation bits. Let A be the n! transitive boards; B the nontransitive boards at Hamming distance one from A. Let Γ be the zero-one bipartite adjacency matrix between these sets, with entry one exactly for one-bit neighbors.

## Exact boundary geometry

Every transitive order has D=binom(n−1,2) arcs whose reversal leaves A (the n−1 consecutive pairs simply swap the order and remain transitive). Reverse an arc between positions with g intervening vertices. The new directed cycles of length three are precisely the g triangles consisting of the reversed edge and an intervening vertex: all other triples still point forward.

For g≥2, another one-edge change can restore transitivity only by reversing the original edge, as this is the unique common edge of all those triangles. Thus the corresponding negative board has precisely one positive neighbor. If g=1 the affected interval is a consecutive triple, now cyclic, with uniform outside comparisons to that block. Reversing any one of the three internal edges makes it transitive and hence produces a positive neighbor. These are its exactly three positive neighbors (any successful flip must destroy the existing directed triangle).

Each positive order has s=n−2 edges with g=1 and l=(n−2)(n−3)/2 edges with g≥2. Counting incidences therefore gives the exact two negative populations:
                |B_3|=n!(n−2)/3,  |B_1|=n! l.
No other nonzero negative boundary degree occurs.

## Gram operator and spectral norm

Identify positive orders with S_n. For j=1,...,n−2 let R_j cyclically rotate the labels at positions j,j+1,j+2 (a right action of the cyclic permutation of these three positions). The degree-three boundary neighbor connects the three transitive orders obtained by the rotations of that block; the orientation-distinct fourth through sixth orders belong to the opposite cyclic block. Therefore
                   ΓΓ^T = l I + Σ_j (I+R_j+R_j^−1).
Each summand I+R_j+R_j^−1 is three times an orthogonal projection, since R_j has order three. In particular ΓΓ^T≥l I, so Γ has full row rank n! for n≥4. For n=3 it has rank two.

All row sums equal l+3s, and the matrix is symmetric nonnegative. Hence its spectral norm is exactly
                 ||Γ||² = (n−2)(n+3)/2 = N+n−3.
The regular positive-boundary graph has two rotation-connected components (even and odd permutations). Indeed consecutive three-cycles generate A_n: at n=3 this is immediate, at n=4 the cyclic rotations of the first three names conjugate the last-three cycle to give the 3-cycles involving 4, and the induction uses A_(n−1) transitive on ordered distinct pairs for n−1≥4. Since those and A_(n−1) generate A_n, the result follows. Thus the top eigenvalue has multiplicity exactly two, with the two parity classes providing witnesses. This is an exact alternating-group seam in the full labeled tournament hypercube, rather than only an isomorphism-class count.

## Consequence: elementary formula leaf lower bound

Every De Morgan formula (AND/OR/NOT, arbitrary fan-in) for T has at least N+n−3 variable occurrences. Proof directly via the usual positive-versus-negative traversal: push NOT to leaves without increasing occurrences. At an OR node each positive input chooses a true child and every negative input remains false for that child, so split the current relation matrix into a disjoint partition of rows. At an AND node each negative input chooses a false child, splitting columns. For a vertical or horizontal block partition the squared operator norm of the parent is at most the sum of the squared norms of the children (Cauchy–Schwarz, or summing Gram matrices). At a leaf each relation pair necessarily differs in the same named variable; since Γ only has Hamming-distance-one edges, the remaining relation is a matching with operator norm≤1. Induct on the formula tree to get number of leaves≥||Γ||². No external spectral-complexity theorem is needed.

For n=3,4,5,6 the exact spectral lower bounds are 3,7,12,18, respectively. For n≥4 it exceeds the raw number N of input variables by n−3. It also improves the simple Fourier-degree bound N−floor(n/2) for transitivity; neither is a claim of exact formula size. There is a trivial O(n³) leaf upper bound from checking each directed triangle, so the asymptotic gap in formula size remains.

Independent check: all 33,864 labeled boards for n=3,…,6 were classified by degree scores (a tournament is transitive iff all outdegrees are distinct), and every one-bit boundary adjacency was counted. The counts of negative degrees (1,3) are (0,2),(24,16),(360,120),(4320,960). They match the exact population formula and Gram row sums above.

## Structural joins

- [Transitive spectral single-flip bank](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/05-knowledge/results/lagrange_transitive_spectral_single_flip_bank_distance_20261211.md): observing individual sign-vector flips exposes information not obtained by aggregate scores. This boundary classification instead names arc flips, and yields an explicit rotation Gram operator.
- [Four-tournament two-arc selectors, Paley 19/163](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/research/four-tournament-two-arc-selectors-paley-19-163.md): two opposite controls span all isomorphism types under an intershore parity condition. Our boundary contains a different three-way local rotation on a consecutive triple; no identification of the two infinitesimal moves is made.
- [Vitali Cayley–Dickson odd-cycle conflict form](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/04-computation/vitali_cayley_dickson_s137.py): overlaps of odd cycles distinguish interacting from independent moves. In the negative board here all local directed triangles either share a unique edge (one repair) or are one isolated cycle (three repairs), supplying an exact Gram contribution.
- Peer [Condorcet winner-or-none certificate](https://github.com/eliottcassidy2000/math/commit/0e81cb6ed20c523b853c56476000960b9d9a4c86): a positive star and negative functional graph price a different predicate. Transitive order's named triple rotations instead give a spectral formula bound. This extends our earlier [top Fourier matching support](https://github.com/eliottcassidy2000/math/commit/48f902e7ae42a14cf9e3cdc8e4da4550a6cc1bf9) in a genuinely different complexity measure.

No general superquadratic majority theorem, Erdős #151 solution or PH noncollapse conclusion is inferred.
