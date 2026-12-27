# Reversing only a quotient defeats the whole named cover, cycle and spectral deck

For a tournament quotient Q on labelled sites and nonempty tournaments G_i on disjoint named sets, let
```
T=Q[G_i],      U=Q^op[G_i].
```
Only the between-fiber arcs are reversed. For **every literal vertex subset** S, the tournaments T[S] and U[S] agree on:
- every unmarked path-cover count (ordered or unordered, full or partial);
- the number of directed simple cycles on every support, hence their cycle-length profiles;
- adjacency and skew-adjacency characteristic polynomials.

There are strong, nonconverse and nonisomorphic examples at all orders 3s with s≥6 that additionally agree on every named parent score and the score multiset of each named one-vertex deletion. In particular the entire one-vertex Hamilton deck, with cards named, is blind to this distinction. This does not assert collision of the actual isomorphism classes of the deleted tournaments.

## Why all cover and cycle data agree

In each path reverse the order of maximal fiber runs, leaving the directed vertex order inside every run unchanged. All cross arcs are then valid in U. The operation is involutive, preserves support and path labels, and can be applied to every path in a disjoint cover. For a directed cycle crossing fibers, do the same operation to its cyclic list of maximal runs, modulo cyclic rotation. Cycles in one fiber remain unchanged. All arguments apply after arbitrary named deletion.

## Why all spectra agree

For either adjacency convention on an induced card, write its matrix as B+ZCZ^T, with B block diagonal on the surviving fiber interiors, Z the fiber indicator matrix and C the quotient adjacency or skew-adjacency matrix. Reversal of the quotient replaces C by C^T and leaves B,Z fixed. For an indeterminate z, set D=Z^T(zI−B)^(−1)Z, which is diagonal. The characteristic polynomial is det(zI−B) det(I−CD). Transpose the last determinant and then use det(I−DC^T)=det(I−C^TD). This works over rational functions and hence for the full polynomial. Empty fibers can be dropped.

## A strong 18-vertex founder and padding

Take Q to be a directed triangle, and use the six-site tournaments of lexicographic masks 16,18,83 as its three fibers. A one bit on pair i<j means i→j. Their common sorted score sequence is (1,1,2,3,4,4); all three are strong. The masks are distinct minimum representatives under all 720 relabelings; their converses have minimum representatives 16,22,83 respectively. Direct DP verified every one of the 262,143 nonempty named Hamilton-card counts; the full common count is 91,581,151,623. It also checked all 18 corresponding one-deletion score multisets, with no mismatch.

The examples are strongly connected because the quotient is a directed triangle. Any proper module lies in one of its three fibers: if it meets two fibers but not the third, a site of the third sees those two differently; if it meets all three and omits a site, that site sees the other two fibers differently. Thus the fibers are the three maximal proper modules. Their distinct types force the identity matching in an ordinary isomorphism, impossible after quotient reversal. In a converse isomorphism the multiset of their three types would have to match their converse types, and it does not.

Equal fiber sizes imply equal named parent scores. After one deletion the affected fiber still has the same external degree contribution to each of its surviving labels. The other two fibers merely swap which suffers an external loss of one upon reversing the quotient. Since their internal degree multisets are equal, their combined score multiset is unchanged. Prepend an equal transitive set of sources inside each fiber to reach every s≥6. Internal score multisets stay equal, the types remain distinct (the six-site strong component recovers each founder), and for positive padding the child types all have sources but no sinks, so the type multiset is still not closed under converse. The whole tournament remains strong.

This strengthens the [same-cover metagraph collision](https://github.com/eliottcassidy2000/each-problem/commit/83d0ca69477afd0649f75abf445b8680c4774076) in the direction of named induced-card invariants. It does not calculate distance to a third board or claim full reconstruction failure.