# Which three-level tournament score fibers have isolated boards?

A move is a single arc reversal preserving the multiset of outdegrees. Consider exactly three consecutive scores (k-1,k,k+1), all present. **There is an isolated board with multiplicities ((a,b,c)) if and only if (a=c), (b) is odd, and (a\ge b+2).** For every such triple there is a strongly connected isolate, and its score fiber is disconnected even up to isomorphism.

## Necessity

Reversing (u\to v) preserves the score multiset iff (d(u)=d(v)+1): the two changed scores have to swap. Hence an isolate has all arcs (L\to M\to H) between the adjacent score classes. Every middle vertex beats all (c) high vertices and loses to all (a) low vertices. Its internal score is constant, so (b) is odd and (k=c+(b-1)/2). The total score is also (nk+c-a=n(n-1)/2). Substitution gives ((c-a)(n-2)=0), hence (a=c). A low vertex gets (b) wins from the middle alone, and its average number of internal wins is ((a-1)/2), giving (k-1\ge b+(a-1)/2) and thus (a\ge b+2).

## A witness for every allowed triple

Choose a regular tournament on (M). Label each outer class by residues modulo (a) and set (r=\lfloor (a-b-2)/2\rfloor). Between (L) and (H), initially let low label (i) beat high labels (i+1,\dots,i+r), with every remaining cross arc pointing from high to low.

* For odd (a), use regular tournaments on both outer classes. Each low row wins (r) cross arcs, and each high column loses (r). The resulting scores are (k-1,k,k+1).
* For even (a=2s\), deleting one vertex from a regular tournament of order (a+1) gives exactly (s) internal scores (s-1) and (s) scores (s). In (L), place the smaller internal scores at labels (0,\dots,s-1); in (H), put the larger internal scores at those labels. Add low wins on those (s) diagonal cross arcs, which are unused by the cyclic band. These are exactly the rows needing one extra win and columns needing one extra loss.

In both cases every high vertex still beats some low vertex, and every low vertex still loses to some high vertex, since (r+1<a). The full (L\to M\to H) seams then imply strong connectivity. No neutral single flip exists. Reverse a directed triangle using one vertex per shore and a high-to-low return. The reversal preserves all named scores but creates two legal unit-downhill moves, making the new board nonisomorphic to the isolate. Strong connectivity is also unchanged: for any subset, its number of outgoing cut arcs is the sum of its named scores minus its number of internal pairs.

This extends the equal-return cyclic construction (the case (a=b+2)) and complements the [two-level connectivity theorem](https://github.com/eliottcassidy2000/each-problem/commit/bb14c3a264697c977e0b9da2124abee1f867ba73). In particular, odd orders (n\ge7) all admit a strong disconnected three-level fiber (take (b=1)); no even order can have an isolated three-level board. This says nothing about even-order disconnection without isolates, or connectivity when mixed triangle reversals are free.

At order seven the only isolated pattern is (2223444): both outer shores are cyclic triples and the high-to-low seam is full. There are (7\binom63 2^2=560) labeled isolates. An independent exhaustive scan of (2^{\binom n2}) tournaments at each (3\le n\le7) gave isolate counts (0,0,0,0,560).

## Archive connections

* [Transitive permutohedron](https://github.com/eliottcassidy2000/math/commit/47f9435010ef44e921bd735bd9066e08deedac49): adjacent-score swaps connect the transitive fiber; here adjacent-score arcs all face the wrong way.
* [Pair-site gluing](https://github.com/eliottcassidy2000/math/commit/4d3b0f90f4cd3c0ca22942a5ddd9b910ffdf61a4): one cyclic triple is the smallest obstruction to a glued linear order and here is the smallest needed move to escape the isolate.
* [Strong deck root](https://github.com/eliottcassidy2000/math/commit/bed8021008801562aaef0d533f9e3dc51f28b4e5): a three-child directed-cycle root enforces strongness in a different fiber; the partial return seam above shows full module structure is not needed for the score-fiber witness.
