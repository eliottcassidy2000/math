# Entire Betti series of tournament simplex blowups, with exact Cohen–Macaulay criterion

Ordered circle 30/223, source directory 000212 (README pinned a9d52cd52f439085d5bcb306a8c318cd258878e9), pure Stanley–Reisner geometry, not an extension to algebraic attack or regularity estimates there.

Let Δ(T) be the simplicial complex of transitive vertex subsets of a tournament T, including the empty face. It is the independence complex of its cyclic-triple hypergraph. Keep this distinct from GLMY path homology of T. Its face ring is R_T=K[x_i]/(x_i x_j x_k: {i,j,k} cyclic). Let T(m) replace each vertex i by a transitive tournament on m_i>=1 vertices, with uniform arcs between blocks. Let Δ'=Δ(T(m)) and N=sum_i m_i.

**Face enumerator.** A subset W of new vertices is transitive iff its block-support S is transitive in T. A directed cycle in a tournament contains a directed triangle. No cyclic triangle can meet exactly two uniform blocks, and none lies inside a transitive block. Consequently the face enumerator is

F_Δ'(t)=sum_{S in Δ(T)} product_{i in S} ((1+t)^(m_i)−1).

The Hilbert series is F_Δ'(z/(1−z)) by grouping monomials by support. Thus the marked Hilbert series is obtained by replacing every variable contribution z/(1−z) by (1−z)^(−m_i)−1 before the support sum.

**Full Betti series.** Let β_{p,S} be the squarefree multigraded Betti number of R_T as a module over the original polynomial ring. For every W projecting to S,

β'_{p,W}=β_{p−|W|+|S|,S}.

Indeed Δ'|W is a simplex expansion of Δ|S: projection to support and choosing a distinguished vertex in each occupied block give simplicial maps. Their composite on Δ|S is identity; the composite on Δ'|W is contiguous to identity because the union of any face with its chosen representatives has the same support. So reduced homology agrees in all degrees over every field. Apply Hochster's formula β_{p,W}=dim reduced H_(|W|−p−1)(Δ|W;K).

Writing B'(u,v)=sum β'_{p,W} u^p v^|W|, the exact ordinary bivariate series is

B'(u,v)=sum_{p,S} β_{p,S} u^p product_{i in S} [((1+uv)^(m_i)−1)/u].

The quotient by u in each factor has no negative powers. Includes β_{0,empty}=1. As a result, the Castelnuovo–Mumford regularity of the FACE RING in this geometric family is invariant (every contribution keeps |W|−p=|S|−p_original). The projective dimension becomes max_{β_{p,S}!=0}(p+sum_{i∈S}(m_i−1)), and depth is N minus that maximum. These are exact without genericity assumptions.

**Cohen–Macaulay criterion.** Δ' is CM over K iff Δ is CM over K AND each vertex with m_i>1 is contained in no cyclic triangle in T. Proof: maximal faces of Δ' consist of all vertices of blocks in maximal faces of Δ. A CM complex is pure with connected facet adjacency graph (facets sharing a codimension-one face). If a duplicated vertex appears in one macro facet but not another, along any facet path crossing between these classes the symmetric difference includes an entire block of at least two vertices, contradicting ridge adjacency. Thus every expanded vertex must be a cone vertex of Δ. A vertex is cone iff it appears in no cyclic triple: exactly then adding it to every transitive subset stays transitive. Duplicating only cone vertices adds polynomial variables to the face ring; this preserves and reflects CM. This proves both directions, including the simplex case. In particular, a uniform blowup by m>=2 of *any* nontransitive tournament is not CM, even though the induced-topology regularity is unchanged.

Example: a C3 macro with blocks a,b,c yields F=(1+t)^(a+b)+(1+t)^(a+c)+(1+t)^(b+c)−(1+t)^a−(1+t)^b−(1+t)^c+1. B'=1+u^(-2) product_{w∈{a,b,c}}((1+uv)^w−1). It has regularity 2 and depth 2 for every size; dimension max(a+b,a+c,b+c), so only (1,1,1) gives CM. The uniform double (six vertices) has B'=1+8uv^3+12u²v⁴+6u³v⁵+u⁴v⁶. Every nonempty induced block support of three has a circle in this complex; no claim about the original tournament path homology.

Exact checks: all labeled macro tournaments on 1..4 vertices and every m_i in {1,2}: 1098 blowups, 84,750 induced supports compared via actual augmented simplicial chain ranks over F2, and all 1098 depth=dimension vs the criterion. The proof itself is field-independent.

Hochster's formula reference: Hochster, “Cohen–Macaulay rings, combinatorics, and simplicial complexes,” Ring Theory II (1977); the later primary work [A colorful Hochster formula](https://www-users.cse.umn.edu/~reiner/Papers/ColorfulHochster_JCA.pdf) is another viewpoint on graded face-ring resolutions.

## Crosswalk
- March [THM-152 transitive tournament simplicial Pascal identity](https://github.com/eliottcassidy2000/math/commit/91fe9113f8494c50aa202c8e9fd10ae71a5af2cb) supplies the simplex inside the block, but the whole Δ is not the Ω complex of arbitrary T.
- May [two-adic row-family T[K2] blowup](https://github.com/eliottcassidy2000/math/commit/89580156076d1ee3333b646108f33fcd2daa8f8d): iterating this row step preserves regularity while immediately destroying CM for a nontransitive macro.
- August [THM-3235 blowup decimation and observer twins](https://github.com/eliottcassidy2000/math/commit/b1cb3f6d24344eb99f273e39bb545d3f98fb7668): the topological projection here explicitly collapses the twin block, but internal supports retain graded multiplicities in the Betti series.
- Peer U0CR4NGT013 Slack 1797997695.736549: all-grade certificate Hilbert series for read-once AND/OR trees. This complementary squarefree face-ring series allows cyclic triple obstructions with shared variables and identifies what survives a block projection.

No claim of a full Fröberg equality or other open conjecture. The exact invariant is for the transitive-subset complex only.
