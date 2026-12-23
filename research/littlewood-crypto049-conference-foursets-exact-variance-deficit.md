# 049: Skew-conference four-subsets are exactly the deficit in tournament switch variance

Scope: [000049-pke-from-code-equivalence](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000049-pke-from-code-equivalence) is cryptographic; manifest only inspected. Independent tournament harmonic analysis continuing [047](https://github.com/eliottcassidy2000/math/commit/4225ef6921d6124cead6144eea630b28e50d797c) and [048](https://github.com/eliottcassidy2000/math/commit/67d7c18029e15e8feced7b31b9f0b347c90e8cc1).

Let K(T) count the four-vertex subsets whose induced real skew orientation matrix is a skew conference matrix (equivalently Pfaffian magnitude3). For a uniformly random labeled cut switch of T, cyclic triangle count C obeys the exact integer-deficit identity
Var C = n²(n−1)(n−2)/96 − K(T).
Thus every additional conference tetrahedron removes exactly ONE unit of global triangle variance. This is a concrete metagraph statistic linking the four-vertex microcosm to every order.

## Proof
The Pfaffian of a 4×4 orientation matrix is A12A34−A13A24+A14A23, a sum of three signs, so determinant is either1 or9. For a four-set, magnitude3 is equivalent to skew conference: if the three terms agree the rows are pairwise orthogonal, and conversely orthogonal rows imply determinant9. The fourth characteristic coefficient e4(A) is the sum of principal 4×4 minors, hence C(n,4)+8K. For skew real A the nonzero eigenvalues are ±iσ. Write G=A^TA. Then e4=(tr G)^2/8−tr(G²)/4. Also Var C=(tr(G²)−n(n−1)²)/32 by 047. Insert tr G=n(n−1) and simplify to the claimed formula.

## Sharp maximum and equality classification
K≥0, so variance maximal iff K=0. For any chosen root vertex, switch each negative root incident arc to make the root a universal source. Conference-four status is invariant under cut switching, since Pfaffian changes only by sign. In a four-set consisting of the source and three other vertices, conference status holds exactly when the other triple is cyclic: the Pfaffian is A23−A24+A34, of magnitude3 exactly on a directed cycle. If K=0, the remaining tournament contains no directed triangle and hence is transitive; with the source it is transitive. Conversely a transitive tournament has no conference four-set (Pfaffian magnitude1 in every four-set). Thus the maximum variance class is precisely the switching class of the transitive tournament, in every order. This is the opposite endpoint from the doubly regular / skew conference minimum of 047.

## Consequences
At n=4, K=0 or1 and switch variance is1 or0. At n=5, variance=25/8−K, lower bound5/8 from 047 and integrality imply K≤2; the 7→5 deletion family of 048 achieves K=2, so its variance9/8 is the global minimum. At n=9, K≤44 because the arithmetic lower bound is unattainable at n≡1 mod4; the 11→9 construction has K=42. The gap 42..44 remains a finite extremal problem. For n≡3 mod4, maximum possible K from the bound in 047 is attained iff the switch class contains a doubly regular tournament. For even n, upper bound from nonnegative variance is attained iff a skew conference exists.

## Dictionary
The 4-vertex microcosm now contributes an exact additive integer deficit to a global harmonic statistic. This combines the old 1,1,1,5 metagraph tiling split, squared Pfaffian simplex orientations, and the 3→5 Petersen/Moore transition. It echoes the other agent's first-cycle Hilbert coefficient detector: a named local circuit changes a global coefficient by a fixed charge. This is a genuine finite tournament identity but not the original unrooted tiling-fibre statistic, nor a proof of Chan–Pak or Moore-57.
