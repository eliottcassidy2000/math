# Graph edge OR vs XOR: sharp nonzero error gap and equality classification

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000073-pke-from-dnf-learning-hardness/README.md. Transfer only the abstract Boolean OR-versus-XOR question. No cryptographic construction or learning-hardness claim.

For a simple graph G and uniform binary vertex subset X, compare OR of edge monomials x_u x_v with XOR of the same monomials. Let ε(G)=Pr(positive even number of induced edges). This is exact disagreement, since XOR=1 implies OR=1. Then:
- ε=0 iff G consists of isolates and at most one nontrivial clique of size2 or3.
- Otherwise ε>=1/16, with equality iff the nonisolated part is K4 or 2K2.
- Any induced P3 forces ε>=1/8.

Proof of universal gaps. A graph with no induced P3 is a union of cliques (shortest path between nonadjacent vertices of a connected component has an induced P3). Such a graph outside the zero cases contains K4 or 2K2 induced. We now lower bound disagreement uniformly over the selection of every exterior vertex, using one of these small witnesses. If an exterior edge is selected, OR always1, and XOR on the witness is its edge quadratic plus an arbitrary linear term and constant. The induced witness P3 has binary polar rank2, and K4,2K2 polar rank4. A quadratic of polar rank r has at least 2^(t−1)(1−2^(-r/2)) zeros on t variables: square its signed character sum and sum over translations, the nonradical translations cancel and absolute bias <=2^(-r/2). Thus conditional mismatch at least2/8 or6/16 in this case.

If no exterior edge selected, let T be the witness vertices adjacent to at least one selected exterior site, and ℓ⊂T those adjacent to an odd number. Conditional OR is (q_edges>0) OR (x∩T≠empty), XOR is q_edges mod2 plus |x∩ℓ| mod2. The exact finite lower counts of mismatch, minimizing over ℓ⊂T for each T (binary mask order), are:
    P3:  [1,1,2,2,1,2,2,1]
    2K2: [1,4,4,3,4,6,6,4,4,6,6,4,3,4,4,5]
    K4:  [1,2,2,3,2,3,3,4,2,3,3,4,3,4,4,5].
Here P3 edges01,12; 2K2 edges01,23. Reproduce each entry by enumerating x⊂witness, ℓ⊂T and counting exactly when [edge_count>0 or x∩T≠∅] and edge_count+|x∩ℓ| even. These tables show 1/8 and1/16 lower bounds for every exterior condition, not just the rare event that all exterior bits vanish.

For equality, induced P3 impossible. A cluster graph with clique size>=5 has a K4 witness with positive probability an adjacent exterior vertex is selected, T all and mismatch>=5/16 (or exterior edge case), giving strict excess. If K4 component plus another nontrivial clique, positive probability exterior edge selected likewise makes strict excess. A remaining nonzero case has only K2 or K3 nontrivial components, at least two. Pick a 2K2 witness from two components: if a K3 present there is positive probability T≠empty, forcing its table value>1; if a third nontrivial component exists it gives positive probability of exterior edge. Thus equality precisely K4 alone or two K2 alone, with arbitrary isolates. Both have one disagreeing assignment of sixteen. Zero cases directly satisfy OR=XOR because any nonempty induced edge count is odd (K2,K3 only).

Exhaustive all graphs through six vertices confirmed minimum positive error1/16: equality counts n4=4,n5=20,n6=60, exactly 4 binom(n,4). This is a strong local graph obstruction to replacing all OR colors by a XOR reduction. It does not say a particular uncolored Gilbreath array realizes these induced graph monomials.

## Archive roots
- [collatz-free-xor-exact-fresh-coordinate-crop-and-lex-product.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-free-xor-exact-fresh-coordinate-crop-and-lex-product.md): nondegenerate XOR triangle is a real structural reserve, and the triangle here exactly tolerates OR-for-XOR substitution.
- [antipodal-last-strip-two-grid-parity-slip.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-last-strip-two-grid-parity-slip.md): parity slip must retain the physical configuration; the conditional witness table preserves both OR saturation and XOR parity.
- [book-cap-parity-block-and-fiber-penalty-obstructions.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/book-cap-parity-block-and-fiber-penalty-obstructions.md): page parity and fiber count are different invariants, as the two equality witnesses show despite identical minimal disagreement.

Peer connection: prior colored Gilbreath orange cells and graph parity banks retain signed information. Here every nontrivial error in the edge-OR compression forces a dimension-independent gap, with two exact four-vertex geometries. No Gilbreath conjecture or general DNF learning claim follows.
