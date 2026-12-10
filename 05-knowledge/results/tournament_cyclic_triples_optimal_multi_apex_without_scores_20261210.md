# Exact number of apex marks when even the tournament scores are absent

2026-12-10. Extend [the one-apex reconstruction from cyclic triples and scores](tournament_apex_reconstruction_without_old_gram_20261210.md). If the old score vector is not supplied, the optimal number of apexes, with their contacts known and only cyclic triples read, is an explicit parameter of the strong-module tree.

Assume n≥2 and begin with the labeled cyclic-triple hypergraph of the original tournament. Every further apex is assigned known binary contacts to the old vertices; between apexes choose arbitrary fixed orientations. The task is to recover all old orientations for **every** tournament in that old labeled hypergraph fiber. Let s be the largest number of singleton children at a linear node of the common strong-module tree (take s=0 if there are no linear nodes). Then the least number of apexes in the nonadaptive design is
\[
                          b=\max(1,\lceil\log_2\max(1,s)\rceil).
\]
This count does not concern the number of individual triangle queries. For n≤1 no apex is needed.

## What the apexes read

Assign each old vertex a binary word of length b, with the jth bit choosing its contact to apex j. Two old vertices with distinct words admit an apex whose signs to them differ, so the corresponding cyclic-triple bit reads the old arc uniquely. Equal words are entirely blind for that old pair: any single apex is a source or sink relative to it. Triples with two or three apexes cannot encode any old pair, since they contain at most one old vertex. Thus the only direct constraints added on old orientations are on pairs with unequal words.

## Lower bound

At a linear node with s singleton children, if two of their words agree, choose some realization of the quotient order in which those two singleton children are consecutive. The old cyclic-triple fiber permits this order, because a linear quotient can have its children arbitrarily ordered while leaving all internal tournaments and exterior contacts unchanged. Swap the adjacent pair. It changes exactly their mutual arc and keeps all old and new cyclic triples unchanged. Hence all s singleton children at that node need distinct words. Also for n≥2 the old cyclic-triple hypergraph alone never reads all labeled orientation bits, since globally reversing the tournament preserves it and changes every old arc. This gives both lower bounds.

## A design attaining the bound

Use the palette of \(2^b\) words. Traverse the common strong-module tree bottom-up, assigning words to singleton children of each internal node not already assigned. At every linear node give its singleton children distinct words (there are at most s). At an internal node with only singleton children, ensure at least two different words occur: for linear nodes this is automatic and for prime nodes choose it explicitly. At a node with a non-singleton child, that child is already nonuniform, so the parent is automatically nonuniform. Thus every nontrivial module in the tree contains two words, and any two children of a linear node have a pair of vertices with different words: if one child is non-singleton it is internally mixed, and if both are singletons they were assigned distinct words.

Now every pair of children at a linear node can be compared, reading the required total order. At a prime node, knowing its quotient up to converse is part of the cyclic-triple structure theorem. Its nonuniform module has some unequal-word pair in different children (otherwise all vertices would have one word), and a single such comparison chooses the converse sign. The common tree and both orientation facts follow from the [cyclic-triple interval inversion theorem](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf). Recursing resolves the old tournament. This construction uses no scores or numerical Gram column and is valid for decomposable tournaments too. It is not a theorem about recovery from scalar Hamiltonian counts.

## Adaptive designs do not lower the worst-case apex count

For the lower bound on s, initially keep the s singleton children contiguous in an otherwise fixed linear order. After each newly assigned bit, within any still unresolved contiguous block stably partition its children into the two bit classes (choose their relative block order, but do not commit to order inside each). All triangle answers already given are consistent, since a block of children with identical earlier words had no internal comparisons. This leaves a contiguous unresolved block of size at least \(\lceil s/2^b\rceil\) after b rounds. If that is greater than one, two children in it can still be swapped while preserving every answer. The one-apex lower bound for n≥2 needs no adaptation argument. Thus the same minimax count holds even if apex contacts can be chosen using all earlier readings.
