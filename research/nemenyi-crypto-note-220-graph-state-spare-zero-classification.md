# Exact zero-spare penalty families for qubit graph states

Inspired by [note 220](https://github.com/anthropics/crypto-notes/tree/main/notes/000220-quantum-entropy-new-inequality), its spare-copy entropy penalty, and the graph-state phase work. Restrict throughout to pure qubit graph states on finite simple graphs. For a named family F of t≥4 distinct sites define Δ_F=Σ_(u≠v∈F) S(u|v).

The possible zero-penalty families are EXACTLY:
1. all sites isolated;
2. an independent family of nonisolated false twins, every site having the same external neighborhood;
3. a clique family of true twins, every site having the same external neighborhood (possibly empty);
4. a star family with one hub and t−1 leaves each attached ONLY to that hub; the hub may have arbitrary external neighbors.

Every other family has Δ_F≥2 bits. Moreover each zero family admits single-qubit Pauli bases in which its sites share the same classical bit, except the isolated case (which has a deterministic bit in its X basis). Consequently for disjoint families of size≥4 as in the source, the Zhang–Yeung inequality for representatives holds for graph states with penalty coefficient 1 rather than 100000. This is a restricted graph-state result, not a quantum entropy-cone theorem.

Proof. For graph states, S(U)=rank_F2 A[U,V\U] bits. One way to see this directly is to expand the state in computational bases: across the cut the internal quadratic phases are local unitaries, and the remaining cross phase is (-1)^(x^T A y); rows of the amplitude matrix are identical or orthogonal in groups indexed by the image of A^T. The nonzero Schmidt probabilities are equal, exactly 2^(−rank A). In particular S(u)=1 iff u is nonisolated. Each unordered pair contributes 2S(uv)−S(u)−S(v) to Δ.

Two isolates contribute zero; an isolate and a nonisolated vertex contribute 1. Among nonisolated vertices, contribution is −2 exactly for an isolated Bell-edge component, 0 when the two external adjacency rows are dependent nonzero together (cut rank1), and 2 when independent. A contained Bell pair and another nonisolated vertex give two external contributions of 2 each. Let a=#isolates in F, b=t−a, h=#contained Bell pairs. If a≥2 and b>0, lower bound ab−2h≥b(a−1)≥2. If a=1,b≥3 then h=0 gives b≥3, while h>0 has ≥4 extra positive contributions from any contained Bell pair's two edges to another nonisolated site; ab−2h≥0. If a=0 and h>0, contributions from contained pairs and remaining b−2h sites are at least −2h+4h(b−2h)+8 C(h,2), positive ≥2 for t=b≥4. With a=0,h=0 the total is even nonnegative, zero iff every pair has cut rank1.

For such an all-nonisolated family, a nonadjacent pair with rank1 must have identical full neighborhoods. An adjacent pair either has one vertex a leaf of the other, or the external rows coincide and are nonzero. If a leaf u and its hub v both occur, every other family vertex w is nonadjacent to u, hence its neighborhood is exactly {v}. This is case4. Otherwise all pairs have identical neighborhoods outside themselves, so for every triple the internal edges are all present or all absent (compare the other two vertices' adjacency rows at the third). Thus the family is a clique or independent set, and its external neighborhoods coincide. This proves the list and its converse.

For the classical readout assertion, graph-state stabilizer K_u=X_u ∏_(w adjacent u) Z_w. False twins satisfy K_uK_v=X_uX_v; true twins satisfy K_uK_v=Y_uY_v. A leaf satisfies K_u=X_u Z_hub, so use X for leaves and Z for hub. Isolates satisfy X_u individually. Thus in any zero family there is a local Pauli on each representative that agrees with a spare observable, and the pure state is stabilized by their product. Tracing out the spare makes the representatives' density operator commute with each chosen local Pauli. Hence the joint state of representatives is diagonal in the corresponding product Pauli basis, i.e. classical. Apply the classical Zhang–Yeung inequality when total Δ=0. If any family is not zero, Δ≥2, and its coefficient one covers the entire possible left-hand side I(c;d)≤2 bits (all other terms are nonnegative). This proves the stated restricted inequality.

Verification: exhaustive labeled graphs on 4,5,6 vertices and all named subsets of size≥4, 727104 family tests, zero discrepancies, 885 zero cases, minimum positive penalty2.

Three archive bridges:
- [Trace-determinant maximal zero boxes](https://github.com/eliottcassidy2000/math/commit/b435f2e58c7d19654046541ab360782726d50d82): equality of scalar ranks forces named subspaces to align.
- [Forest checksum zero-component chart](https://github.com/eliottcassidy2000/math/commit/1b4c639238175783a7b6270802e764ef85da3443): equalities within a component are a readout, not just an entropy total.
- [Binary higher carry Pfaffian](https://github.com/eliottcassidy2000/math/commit/7ccef3dda350b01c556e118b8dfe11a0807b7a97): phase and support yield different polar-rank signatures.
- [Shannon's phase-sensitive coherent cut](https://github.com/eliottcassidy2000/math/commit/be32277bddaab7f9aa176e84f113399e344dd6c5) is the complementary entropy correction: here sharp zero-spare phases force a genuine classical representative.

No conclusion about unrestricted quantum states or the general entropy cone.
