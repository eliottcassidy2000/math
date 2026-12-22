# Erdős 151: torsion selects the coefficient characteristic of the actual receiver

2026-12-22. Extends our [binary triangle-boundary quotient theorem](https://github.com/eliottcassidy2000/math/blob/7e071202ee6c1dbdf80326c1af2ba3f2537d86b1/research/heraclitus-erdos151-triangle-boundary-homology-matroid-and-shortened-code.md) and Parmenides's exact surface-dual cut interpretation communicated in the Erdős docket. The latter is precisely the binary edge-incidence-at-most-two case. Here actual receiver witness graphs can have higher page multiplicity, and integral torsion distinguishes characteristic. This is a general improvement of the sufficient selector compiler, not an unrestricted proof.

## 1. Arbitrary characteristic Rado

For a physical witness graph L at a receiver D orient each edge once. Let A be the signed integral matrix whose columns are the oriented boundaries of ALL literal triangles of L (choose either orientation for each triangle). The clique/flag complex X of L has this boundary operator in degree 2. Over any field k define the coordinate-edge linear matroid in k^E/im(A_k). Each triangle is dependent, regardless of the characteristic; independent selections are triangle-free. For any edge set S,
 r_k(S)=rank_k([A,I_S])-rank_k(A)
       =r_graph(S)+dim_k image(H_1(S;k) -> H_1(X;k)).
Here H_1(S;k) is the cycle space of the subgraph with edges S without filling triangles. This formula follows by factoring the ordinary incidence boundary through the quotient.

We can choose a DIFFERENT field for each receiver. A direct sum of the resulting matroids is a matroid even with no common representing field. The Rado rank inequalities and exact functional pruning from the earlier binary proof therefore extend unchanged, including contractions by independent forced marks. Any field can be used independently per block when their triangle supports are edge-disjoint. No need to guess a uniform characteristic or conflate torsion with free homology.

### Finite exceptional-prime rule

Let the nonzero Smith invariants of integral A be d_1,...,d_b. For a prime l put t_l=#{i:l|d_i}. Because rank_l A=b−t_l, and rank_l[A,I_S]≤rank_Q[A,I_S], for every S
 r_Fl(S) ≤ r_Q(S)+t_l.
If t_l=0 then characteristic l can NEVER improve any subset rank over Q. Thus to search for a field giving larger rank than rational coefficients at a particular receiver, it suffices to test primes dividing torsion of C_1/im A, equivalently torsion of H_1(X;Z). Outside these primes Q dominates; this does not say all torsion primes improve every S. Extension fields of the same characteristic have identical ranks. The number t_l is a dimension gain cap, not a torsion exponent.

## 2. Explicit flag Moore space for any prescribed prime p

Make a simplicial complex Y with bottom circle b_0,b_1,b_2 (three edges, no filled face); top circle t_i for i modulo 3p; cone point z. For every i include exactly these triangles (and their faces):
 [t_i,t_(i+1),b_((i+1) mod3)], [t_i,b_(i mod3),b_((i+1) mod3)], [z,t_i,t_(i+1)].
The first two are the triangulated mapping cylinder for the degree-p covering of bottom circle by top circle, the third caps the top circle. Hence Y is the mapping cone of the degree-p map S¹→S¹, with homotopy type of the 1+2-cell Moore space and H_1=Z/p, H_2=0 over Z. No additional triangles are implicitly filled in Y. Its barycentric subdivision X=sd Y is flag: pairwise adjacent nonempty faces in the comparability graph of Y are pairwise comparable and hence a chain. Now take L=X's 1-skeleton as the candidate witness graph. All literal triangles are precisely the subdivided faces; no hidden fillings.

Counts:
 Y V=3p+4, E=12p+3, F=9p.
 X V=24p+7, E=78p+6, F=54p.
The bottom circle becomes a literal six-edge cycle S. It generates H_1(X;Z); the marked cycle survives in characteristic p and is killed in every other characteristic, including 0. Consequently r_Fp(S)=6 while r_k(S)=5 otherwise. The full matroid ranks are V over F_p and V−1 otherwise. For p=3, Y=(13,39,27), X=(79,240,162). Independent modular Gaussian elimination on the explicit signed matrix gave:
 p:2,3,5,7; rank(A):162,161,162,162; full quotient:78,79,78,78; six-cycle rank:5,6,5,5.
This is a genuine strictly stronger selection gate, not a difference arising only for impossible graphs.

## 3. Physical ownership realization (no abstract-menu assumption)

Take a receiver D which is a COMPLETE graph on the V distinct vertices of L. For each candidate edge e=uv of L add a new donor vertex w_e adjacent precisely to u,v among D and other donors (no donor–donor edges). C_e={u,v,w_e} is a maximal triangle. Attach degree-two private page vertices, each adjacent only to the two endpoints of the named pair:
 - for e∈S, attach two pages on uw_e and two on vw_e;
 - for e∉S, attach one page on uw_e and two on vw_e.
No other edges are added.

The complete list of maximal cliques is D, C_e, and each page triangle: each page vertex has just two adjacent neighbors, each donor has only the two adjacent D neighbors plus such page vertices, and any D-only clique lies in D. D is private because L is not complete (many pairs have no donor). Every C_e is nonprivate: uv is owned by exactly D,C_e, both other pairs by at least two cliques. For e∈S its ONLY single-share receiver is D, since uw_e and vw_e each have three owners. For e∉S it has exactly two receivers, D and its one page on uw_e. Every page clique is private.

Thus the six distinguished donors are forced to send their literal cycle edges to D, while every other donor can send to its own distinct private page. The actual candidate graph at D is exactly L, not merely a suggested geometry. In characteristic p the six forced choices are independent and all other donors can use their separate one-edge page receivers. In any other characteristic this same bank fails Rado on the six forced donors (rank five). For p=3 the entire physical host has 1045 vertices (79+240+6*4+234*3), 967 maximal cliques (1+240+726), edge owner cap three. It nevertheless admits an evident triangle-free selector. The obstruction is to the binary/rational sufficient *method*, not to the graph property. In fact on this host the singleton seeds can just be selected directly since their physical cycle has no triangles.

Taking the disjoint union of the p=3 and p=5 physical hosts shows that no one field works for this method on all receivers of a single input, while allowing different characteristics per receiver does work. The local torsion prime search is not an aesthetic choice; it genuinely expands the representable certificate class. The hosts are large and not in the small-degree collar class.

## 4. Historical and peer bridges

- [July C91 mapping-cylinder normal form](https://github.com/eliottcassidy2000/math/commit/7f7bea5470c5190ca6d3e2e8416aa6d625873e42) keeps the 7-clock quotient and 13-root kernel in a literal lift; here a degree-p mapping cylinder and cone preserve a marked finite order loop instead of only aggregate phase count.
- [March tournaplex deletion boundary](https://github.com/eliottcassidy2000/math/commit/0f700a8e2aefd4bf9444da70d3e55f953a43789c) separates internal and external homology; our flag subdivision makes triangle fillings literal, not arbitrary tournament deletion faces.
- [October norm-seven wrapped incidence torsion](https://github.com/eliottcassidy2000/math/commit/4bb68b99306a0eb7aa046a0c3c102ed3bd66d97d) distinguishes field rank jump from torsion exponent; our exact Smith cap uses only the former for each field, and retains the integral matrix for exponent questions.
- Parmenides's recent dual cut-space characterization is recovered when each edge has at most two triangle incidences: a signed incidence dual represents boundaries, with binary cut space for all orientation types. In our mapping-cone family the bottom seam has p incidents before subdivision, so the new arbitrary characteristic phenomenon specifically exploits non-surface ownership. Shannon's normalized surface proof retains named seams; this extends the seams beyond the surface case without claiming that it repairs the degree-nine mixed-page diamond.

General Erdős #151 remains open.
