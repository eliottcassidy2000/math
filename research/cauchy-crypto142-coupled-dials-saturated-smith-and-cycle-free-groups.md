# 000142 — coupled noncoprime dials: exact saturated relation rank and the cycle free group

Cycle 183/223. Read pinned [README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000142-four-sphere-recognition-undecidable/README.md) and actual [idea.tex one-relation/dial CRT argument](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000142-four-sphere-recognition-undecidable/tex/idea.tex#L23-L57). The paper uses special trefoil-block groups and shifts a long commutator relation to encode the word problem. Here remove those special internal relations and solve exact **bare dial product relations** for noncoprime periods. This is independent algebra, not a new undecidability theorem for 4-manifolds or full-source proof audit.

Let periods m_1,...,m_k be arbitrary positive integers, L=lcm(m_i). Write x_(i,j) for free generators, 0≤j<m_i, and impose the L rotated relations
```
 x_(1,t mod m_1) x_(2,t mod m_2) ... x_(k,t mod m_k)=1
       for t=0,...,L−1.
```
No other relations are imposed, and the order of factors is fixed.

## All-period exact abelianization / Smith law

The relation matrix R has row t and column (i,j) equal to 1[t≡j mod m_i]. Its rank over EVERY field is
```
 ρ = Σ_(∅≠J⊂[k]) (−1)^(|J|+1) gcd(m_j:j∈J).
```
All nonzero integral Smith factors are one, so the abelianized presented group is free abelian of rank Σ m_i−ρ. In particular no finite torsion can result merely from the periodic product relation matrix, even when periods share primes.

Proof: by CRT identify Z/L with the product of cyclic prime-power coordinate sets Z/p^e. On each coordinate, the sublattices of integer-valued functions constant on residue classes mod p^a, a=0,...,e, form a nested chain with adapted *integral* bases. To extend one stage to the next, for each old class its indicator is the sum of its child indicators; keep the old indicator and all except one distinguished child indicator to form a new integral basis of that block. Inductively this extends a basis from every stage to the full coordinate lattice. Tensor these bases between primes. The subspace of functions factoring through residue mod m_i is now a coordinate sublattice (span of a subset of the common tensor basis). It is exactly the span of the corresponding columns of R. The sum of these spans is the span of the union of basis subsets, hence primitive/saturated. Their intersections are the analogous function lattices for gcd periods, with cardinalities gcd(m_j). Inclusion-exclusion gives ρ, and saturation of the column lattice proves all its nonzero Smith factors one. Transpose has the same Smith factors, proving the abelianization claim.

For pairwise coprime periods ρ=Σ m_i−k+1, so abelian rank k−1. For two arbitrary periods ρ=m_1+m_2−gcd(m_1,m_2), so abelian rank gcd(m_1,m_2).

## Actual noncommutative group for a shared-prime cycle

For two periods the group itself is free of rank gcd: fixing the other dial allows varying an index within its residue mod gcd; each residue then has just one independent generator with the other its inverse. Likewise pairwise coprime k-period dials yield free group F_(k−1).

There is a genuine noncoprime extension: choose r≥3 pairwise coprime sizes p_1,...,p_r≥2 and periods m_i=p_i p_(i+1) with cyclic indices. CRT makes each rotated relation a product of labeled two-coordinate factors A_i(x_i,x_(i+1)), where x_i ranges over p_i choices. All coordinate tuples occur. Then the group is itself **free of rank Σ p_i−1**, not just the abelianization.

Proof: choose a base value o_i per coordinate. Compare two relations differing only at x_i; cyclically rotate to place the changed adjacent factors together. After canceling unchanged word factors,
```
 A_(i−1)(u,x_i) A_i(x_i,v)
 = A_(i−1)(u,o_i) A_i(o_i,v)
```
for arbitrary u,v in the distinct neighboring coordinates. Put g_i(x)=A_i(x,o_(i+1)) A_i(o_i,o_(i+1))^(-1), so g_i(o_i)=1. The displayed relation first gives A_i(x,v)=g_i(x)A_i(o_i,v), and then A_(i−1)(u,x)=A_(i−1)(u,o_i)g_i(x)^(-1). Thus
```
 A_i(x,y)=g_i(x) d_i g_(i+1)(y)^(-1), d_i=A_i(o_i,o_(i+1)).
```
Every original word relation telescopes to d_1...d_r=1. Conversely arbitrary g_i(x≠o_i) and d_i with that single product relation construct the original edge generators and satisfy every rotated relation. These substitutions are inverse on the presented groups. Eliminate d_r: exactly Σ(p_i−1)+(r−1)=Σp_i−1 free generators. This is a constructive Tietze-equivalent normal form, not just rank inferred from homology.

The smallest odd-cycle example p=(2,3,5), periods (6,15,10), has 31 generators and 30 rotated relations, but only 22 independent Smith directions; the group is free of rank 9. With four primes 2,3,5,7 and periods (6,15,35,14), it has free rank16 and Smith rank54. In the adapted tensor picture the cyclic graph of prime supports records precisely constants, single-prime directions and adjacent two-prime interactions. Nonadjacent mixed directions are absent. An additional operation, e.g. the source's true internal commutator-block relations, is essential to retain harder word-problem phenomena; this bare model does not encode undecidability.

Exact modular rank replay across all sorted triple periods 2..8 at characteristics 2,3,5,7: 336 matrix checks without mismatch against the inclusion-exclusion formula. The field-independent saturation proof is stronger than these tests.

## Archive and peer joins

- [December five movable CRT dials / shortest route supports](https://github.com/eliottcassidy2000/math/commit/419b58200d252db8d13c63759452ae60097c9254) keeps the named independent dial changes. Here gcd of periods with other clocks is exactly the projection that remains; shared-prime cycle directions require joint coordinates.
- [December gap-20 width-two CRT dial cost](https://github.com/eliottcassidy2000/math/commit/5cfd2532886f7263a4c600881501f4c227872f2e): factorization of coherent costs depends on the independent CRT axes. Our common integral function basis is an exact analogous factorization controlling lattice rank, not physical route cost.
- [December coherent shortest-route pivot](https://github.com/eliottcassidy2000/math/commit/91dd0c9a37f10f2b1de276a3a88b3ac1d428c0ec) distinguishes agreements transported together from independently plausible choices. Our noncoprime cycle factorization is the special case where every edge orientation actually has global potentials after retaining the named p_i coordinates.
- Peer [integral semilinear two-arrow order discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1798030688979279) has genuine dyadic conductor/Smith torsion, while the present bare dial matrices are saturated. This is a useful negative control: the physical relation algebra, not the CRT overlap alone, is what must create those torsion slots. The peer's [rank inflation of permutation-return normalization](https://app.slack.com/archives/C0CR5PHT4LR/p1798030755878529) likewise depends on orbit-size gcd rather than the present indicator-span saturation.

This may clarify which CRT coupling mechanisms are too weak for the finite-group ordinary Aut/halting-encoding goal. It supplies no finite-seed group simulation or four-sphere recognition result, and no conjecture is claimed solved.
