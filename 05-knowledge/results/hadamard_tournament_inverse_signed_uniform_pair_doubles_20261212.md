# Two physical tournament doubles are exact skew inverses

The trace-clock determinant orientation suggests keeping two signs per line. Here is a related exact operation on **any** base tournament, with no field or cyclic-address assumption. Let B be its skew sign matrix. Replace each vertex by an ordered pair internally oriented +→−.

* In the signed double S, comparisons between different pairs are B_ij s t for signs s,t=±1.
* In the uniform double U, every comparison between two pairs is B_ij, and **reverse** the inside arc of each pair (−→+).

Then S and U are actual tournament skew matrices, and
```
S^(-1) = U,      U^(-1) = S.
```
Both are integrally unimodular, and both have the same skew characteristic polynomial det((t²+1)I−2tB). Their Hamiltonian path counts can nevertheless be exponentially far apart.

## A local inverse that stays physical

Put v=(1,−1)^T, u=(1,1)^T and J=[[0,1],[-1,0]]. The signed matrix is
```
S=I⊗J+B⊗vv^T.
```
Since v^T J^(-1)v=0, the square of (I⊗J^(-1))(B⊗vv^T) is zero. Thus its one-term geometric inverse gives
```
S^(-1)=I⊗(−J)+B⊗uu^T=U.
```
Both matrices are integral, hence unimodular. In the orthonormal pair basis (u,v)/√2 the signed matrix is [[0,−I],[I,2B]], and its inverse is [[2B,I],[−I,0]]. Schur elimination gives exactly the same polynomial for both. One can therefore read every skew spectral moment before or after changing the contact rule, without reading the Hamiltonian count.

## The unmarked double still determines its base

For a tournament, draw a directed edge u→v in the graph of two-vertex modules when u→v in the tournament and {u,v} is a module (every third vertex has uniform comparison to the pair). Each vertex has at most one module-successor and at most one module-predecessor: two module-successors would give contradictory orientations between those successors by inspecting the two pairs. Each directed path of module pairs is transitive in the ambient tournament, by propagating the outside comparison at each step. Directed cycles are impossible: in a purported cycle with at least three vertices, apply that transitivity to a directed path visiting every vertex once, contradicting the closing arc. Thus this module graph is a disjoint union of paths.

In the uniform double the actual pairs give a perfect matching of its module graph. Each path component must therefore have even size, and has only one perfect matching. The blocks and the base quotient are recovered from the unmarked tournament. For the signed double, take the skew inverse first; inversion commutes with any reindexing. It follows that both constructions preserve and reflect isomorphism of the base and have exactly its automorphism group. There is no need to guess the hidden pair labels.

## Exponential Hamiltonian separation

Use a transitive base on 2k vertices. Its uniform double is transitive, hence has H=1. In the signed double, group consecutive base vertices two at a time. Each induced four-vertex block has five Hamiltonian paths. Their endpoint signs have the transfer matrix
```
[[1,2],
 [1,1]]
```
with rows recording first sign and columns last sign (+,−). For example, index the four vertices as first pair +,− and second pair +,−. Its paths are 0213,1302,2130,2301,3021, directly by the physical arcs. Between consecutive blocks in the forward base order the path connects exactly when the two endpoint signs agree. Thus concatenations alone give at least (1,1) M^k (1,1)^T paths in the signed double. The sequence starts 2,5,12,… for k=0,1,2 and grows as (1+√2)^k; for k=0 the 2 is the empty transfer convention. These are lower bounds, not a model for all routes in the signed double.

Both sides of this separation use the same order and are skew cospectral; neither sheds the original tournament. Inversion literally changes which information the path readout can access. This is not an all-target Chan–Pak selector.
