# Pair-transport metric and logarithmic two-cut barrier for actual rough triprime carriers

This extends [Erdős's full-rank rough-core exclusion](https://github.com/eliottcassidy2000/math/commit/5e8ed31a73ae926875722f823a0e6ec5a0087244) without requiring full rank, and quantifies the earlier cubic carrier graph criterion.

Let P large, H=2sqrt(P)+1, ε=log(1+H/P), y=P^(1/4)sqrt(log P), B=(P+H)/y². Consider any collection of triprime marks in (P,P+H) with all factor labels odd primes >=y. The primes are q_1,...,q_v, each <=B. Write A for the incidence matrix whose rows are marks and columns factor labels (including multiplicities if needed); row sums are 3.

Define the pair-transport distance
    d_A(i,j)=min {||λ||_1 : A^T λ=e_i−e_j},
with value infinity if not feasible. This is an extended metric (triangle by adding coefficients and positive definiteness because A nonzero finite). Finite linear-program dual gives equivalently
    d_A(i,j)=sup {z_i−z_j : ||Az||_∞<=1}.
Thus named pair transport, not determinant alone, is the relevant observer.

**Necessary sharp-logarithmic tariff:** for distinct factors,
    d_A(i,j) >= 2 log(B/(B−2))/ε = (2+o(1)) log P.
Proof: any feasible λ has sum λ=0 from row degree 3. Put u_k=log q_k. Each coordinate of Au lies between log P and log(P+H). Center this interval, yielding |u_i−u_j| <= (ε/2)||λ||_1. Distinct odd primes at most B have |log q_i−log q_j| >= log(B/(B−2)). Infimize. This is exact for finite P where B>2 and positive ε. The estimate handles rank deficient A; it is not a claim every pair is transportable. More generally an integer/q-rational singleton residual m(e_i−e_j) incurs |m| times the same coefficient budget.

## Exact graph metric on minimal square circuits

Suppose each factor appears exactly twice and the triprime marks are squarefree, so the dual carrier G is a simple cubic graph (linearity ensures no multiple edges). Marked factor indices are edges of G, and the equation becomes λ_u+λ_v=0 on every edge except i,j.

1. For connected cubic bipartite G, deleting i,j either leaves a connected graph, in which case no transport exists, or cuts it into exactly two components (no bridge is possible in a cubic bipartite graph: summing degrees on shores of a component would give 3(a−b)=±1). In the latter case each component has one boundary endpoint in each bipartition shore: 3(a−b) is the difference of the two boundary counts, which is zero. Alternating potentials on the two components have amplitudes whose difference is 1 (up to global sign). Hence d_A(i,j)=min{|V_1|,|V_2|}, by minimizing the two weighted absolute amplitudes. This is an exact finite read, not an asymptotic norm estimate.
2. For connected nonbipartite 3-edge-connected cubic G, G minus i,j remains connected. If it is still nonbipartite all potentials vanish, making transport impossible. If bipartite, at least one deleted edge is inside a shore. Degree count forces one inside each shore: 3(a−b)=2(E_A−E_B), with at most two internal edges; the only nonzero-compatible possibility is E_A=E_B=1. Potentials equal ±1/2 uniquely on the two shores, giving d_A(i,j)=|V|/2.

Consequently every actual bipartite cut of size 2 in a rough triprime dual graph must have BOTH sides at least (2+o(1))log P vertices. In particular any actual balanced square circuit of fewer than (4−δ)log P triprime marks has 3-edge-connected dual graph, for fixed δ>0. Likewise a nonbipartite 3-edge-connected dual graph on fewer than (4−δ)log P vertices cannot be made bipartite by deleting two edges. These are arithmetic cut exclusions even when the incidence matrix is very far from full rank.

The result is consistent with the existing actual K3,3/cube/Petersen witnesses and the earlier zero-sum offset carrier classification; it says when actual short interval arithmetic enforces the same cut structure, without assuming a magic factor sum. A complete Andrica failure need not contain such a paired-factor subgraph, and no proof of full rough-site coverage is claimed.

Three archive branches: [Pythagorean pair-space effective resistance](https://github.com/eliottcassidy2000/math/commit/107589a2be7573ac2f2051a24a0778dcab855ed0), [one-fault Petersen cut budget](https://github.com/eliottcassidy2000/math/commit/fdce6ec19750c50ae18c199da97b5ed3ff8ef0fb), [cyclotomic rank-one/rank-two transport charts](https://github.com/eliottcassidy2000/math/commit/94a3525995e39ee2a6d209c70b46cbf05708939c). This is an ℓ1 transport certificate with a genuine arithmetic cost, rather than global rank alone.
