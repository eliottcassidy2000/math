# Moore unsigned pentagon bank: exact spectrum and graph reconstruction

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000072-pke-from-worst-case-equivalence/README.md. Only the abstract idea of intrinsic pair features and exact relabeling is used; no cryptographic algorithm or attack.

Let G be a diameter-two girth-five degree-d Moore graph. Let N be the incidence matrix whose rows are edges, columns undirected pentagons, entries 1 for containment. Let H be the adjacency of the line graph L(G). Then
    NN^t = H²+H+(d−1)(d−3) I.
Indeed diagonal counts (d−1)^2 pentagons through an edge; adjacent pair counts d−1; disjoint pair connected by a joining edge counts1, otherwise0. These appeared with signs in previous note 000071. The H² diagonal is 2(d−1); adjacent entries are d−2 (other edges at the common vertex, no triangle), and disjoint entries count the unique joining edge if present (no squares or triangles). This proves unsigned identity entrywise.

## Full rational rank cutoff
For degree-d regular nonbipartite G, line spectrum is d−2+λ for every adjacency eigenvalue λ, together with −2 of multiplicity |E|−|V|. This follows from signless incidence D, DD^t=dI+A and D^tD=2I+H; nonbipartiteness makes DD^t invertible. Moore adjacency has λ=d, and r,s roots of x²+x−(d−1). Thus unsigned Gram eigenvalues are F(μ)=μ²+μ+(d−1)(d−3) on those line eigenvalues. At d=2 (C5), only rank1. At d=3 (Petersen), spectrum is 20 once,6 five times,0 four times,2 five times; rank11/15. For d>=4, F is positive for every real argument (constant>=3), so unsigned pentagon sums determine EVERY rational edge weight uniquely. In particular HS and hypothetical degree57 have full rational edge rank, unlike C5 and Petersen.

At d=7, line values 12,7,2,−2 have multiplicities 1,28,21,125. Gram spectrum 180,80,30,26 respectively, determinant 180·80^28·30^21·26^125.
At d=57, n3250, adjacency nontrivial eigenvalues 7 and−8 have multiplicities 1729 and1520, respectively (trace and dimension equations). Line values 112,62,47,−2 have multiplicities 1,1729,1520,89375; Gram eigenvalues 15680,6930,5280,3026. Thus 1729 arises as the exact multiplicity of one unsigned pentagon observable family, an arithmetic echo tied to actual spectral geometry. No existence of this graph is assumed.

## Pairwise reconstruction and tolerance
For d>=3, two edge labels are incident in G iff their unsigned pentagon cooccurrence count is >=2 (incident count d−1, disjoint <=1). Thus the unsigned two-edge feature determines H. Since girth5, maximal cliques of H of size>=3 are exactly vertex stars, and each original edge belongs to exactly two such stars. This reconstructs the unlabeled Moore graph from the named cooccurrence table without needing actual directed pentagon order. If up to d−3 columns of N are erased arbitrarily, the same test still reconstructs: incident counts remain >=2 and nonincident counts cannot increase. This is a guaranteed deletion tolerance, not an optimality claim for global reconstruction. At d2 this threshold distinction disappears and C5 is already uniquely specified by parameters.

Signed and unsigned observations therefore have distinct roles: signed pentagons in 000071 are exactly a scaled projection onto cycle space and forget the entire cut space; unsigned pentagons at d>=7 recover even every individual edge weight. At d3 the unsigned radical is exactly the image of the adjacency −2 eigenspace under signless vertex-edge incidence, dimension4. This is a precise explanation of a structural degree transition, not a proof about degree57 existence.

## Archive roots
- [catalan-four-center-cap-two-exact-price-spectrum.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-four-center-cap-two-exact-price-spectrum.md): the physical port spectrum has exact reachability transitions; here unsigned Gram eigenvalues show a rank transition at Moore degree.
- [balanced-clock-spectral-compression-deletion-guarantee.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-spectral-compression-deletion-guarantee.md): deletion robustness can be proved by spectral compression, while the present graph reconstruction uses exact pair-count margins.
- [cubic-parity-petersen-cut-cycle-observer.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-parity-petersen-cut-cycle-observer.md): the cubic Petersen observer forgets cuts but keeps cycles; signed versus unsigned pentagons now gives its complementary real-valued rank law.

Peer connection: exact carousel automorphism decoder and marked Petersen cycle-read laws both suggest retaining intrinsic pairwise features. The pentagon cooccurrence matrix realizes this in a Moore graph and provides a direct spectral test for future 57-degree constructions.
