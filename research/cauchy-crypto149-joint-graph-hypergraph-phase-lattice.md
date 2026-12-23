# Joint character-lattice Smith factors for graph and hypergraph phase banks

Crypto rotation 000149 (190/223). Pinned [source](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000149-inner-product-not-in-ac0-parity): read README's elementary basis example and tex/count.tex definition of the integral character ring. The following is a standalone commutative lattice calculation for abstract graph/hypergraph phases, not the source's leakage problem or any attack, circuit or preprocessing result.

Let V=[n], X_i the character (-1)^x_i, and Lambda=Z[X_1,...,X_n]/(X_i²-1). For a family H of nonempty subsets e of V, let J_e=(-1)^(prod_{i in e}x_i) be the corresponding sign-valued monomial phase. Define the joint lattice

    L_H = {v in Lambda : (prod_{e in S} J_e) v in Lambda for every S subset H}.

The exact invariant factors of the inclusion L_H <= Lambda are, one per W subset V,

    2^F_H(V\W),
    F_H(U)=max_(S subset H[U]) (|union S|-|S|),
    
with H[U] the edges contained in U, empty family giving zero. Sorting these powers gives the Smith form. For ordinary graphs, F_H(U) is exactly the maximum matching number of the induced graph H[U].

## Integral diagonalization

Set A_i=1-X_i, C_i=1+X_i. Then A_i²=2A_i, A_i C_i=0, and the square-free C_W products form an integral unimodular basis of Lambda (triangular in the X basis with diagonal one). Each J_e=1-2^(1-|e|) A_e, where A_e=prod_(i in e) A_i. All elementary phase products preserve integrality on v iff all products of differences (J_e-1) do, by expanding both ways using integer inclusion-exclusion.

For a subset S of edges with union T,

    prod_(e in S)(J_e-1) = (-1)^|S| 2^(|S|-|T|) A_T.

The exponent follows because repeated A_i factors each contribute 2. If v=sum_W c_W C_W, multiplying by A_T annihilates exactly the terms whose W meets T. In the remaining coordinates,

    A_T v = A_T sum_(W disjoint T) c_W C_W.

The factor A_T=prod_(i in T)(2-C_i) has coefficient (-1)^|T| at C_T, a unit. Distinct W disjoint T give distinct basis coordinates C_(T union W). Thus all coefficients of A_T v are divisible by 2^a iff every surviving c_W is divisible by 2^a. Taking a=max(0,|T|-|S|) over all S forces precisely the independent powers stated in the theorem. This is an actual simultaneous diagonal basis, not only an index calculation.

For a graph, take the subgraph with edge set S and exclude isolated vertices. Each connected component contributes v_i-e_i<=1, with positive contribution exactly from trees. Pick one edge in every tree component: a matching, so |T|-|S|<=nu(H[U]). Conversely choosing a maximum matching achieves that value.

For a general hypergraph the matching formula need not hold: two triples meeting in one vertex have coverage minus edge count 5-2=3 but matching number one. More generally an inclusion-minimal maximizing edge family must have at least two private vertices on each selected edge. If a selected edge has zero or one private vertex, dropping it increases or preserves the objective, contradiction. For the complete k-uniform hypergraph and |U|=m>=k, the objective is m-ceil(m/k), achieved by covering U with ceil(m/k) distinct k-edges; it is zero when m<k. No selected union of size w<=m can improve on w-ceil(w/k), monotone in w. Thus the complete hypergraph has explicit Smith multiplicities by binom(n,m).

## Examples and comparison

* Disjoint graph matching on 2b vertices: exponent counts have generating polynomial (3+z)^b, since an edge survives in U iff both endpoints are present. Isolated coordinates multiply each count by 2.
* Star on b+1 vertices: exactly 2^b-1 factors 2, all others units. This follows by requiring center and at least one leaf in U.
* Complete graph on n vertices: exponent k multiplicity binom(n,2k)+binom(n,2k+1)=binom(n+1,2k+1), taking impossible indices as zero.
* The quotient order is 2^(sum_U nu(G[U])) for graphs, revealing an induced-subgraph matching statistic rather than solely the degree sequence. Twin rank-two individual phases can collectively have larger exponent when their supporting edges are disjoint.
* If only each individual J_e (and not every product) must preserve integrality on v, the exponent in the same basis is the largest max(0,|e|-1) among e contained in U. In the graph case this is merely the bit indicating that U contains at least one edge. Thus the full bank preserves additional matching information lost by separate checks.

## Finite replay

For every nonempty simple graph through six named vertices compute the maximum |union S|-|S| over edge subsets S, explicitly through n=5 and by subset dynamic program at n=6, and compare with maximum matching by independent include/exclude edge recursion. 33,861 nonempty graph masks, 59,804 explicit edge subsets in the n<=5 portion; every equality holds. The integral diagonalization proof covers every n and all hypergraphs.

## Archive crosswalk

* [Cyclic character lattices saturating Frobenius depth](https://github.com/eliottcassidy2000/math/commit/bda504950750908b3808611af129b157c5d1b05a) computes integral character depth along divisor chains. The present group is binary and the equivalent depth is an induced matching number; both results use explicit unimodular integral coordinates.
* [Uniform block matching-complement Smith law](https://github.com/eliottcassidy2000/math/commit/24f280d0dceab1d4e2dc98c5c84e7f105d9a036b) gives the Smith spectrum of partition incidence versus its complement, whereas here the full spectrum comes from the induced subgraph of every named support complement.
* [Three-list matching ambiguity](https://github.com/eliottcassidy2000/abstract-structures/commit/bd60e3eb55891eb2d94d9960663e6bf6466e314c) uses joint permutation orbit count; the common feature is that rank of a joint matching carrier depends on actual compatibility, not local marginal cardinality.
* [Peer balanced split/matching seam](https://github.com/eliottcassidy2000/math/commit/e42f286c93e86fb281be8674b67c64264256f5f3) separates overlap powers of two from a global degree factor. Here each power of two is independently explained by vertex coverage minus edge count, and the hypergraph extension identifies the first overlap obstruction.

This supplies a finite algebraic dictionary from partial tournament edge masks and hypergraph faces to integral lattices. The source's unrestricted circuit statement and the open problems Chan–Pak, absolute shtuka, Erdős #151 are not consequences of this calculation.
