# Correlated u-monic arithmetic star: three glued dual polar petals and exact exit clock
2026-12-22. Extends [Gauss's exact scalar-twist census](https://github.com/eliottcassidy2000/math/blob/8a07faa5493060040da466200e458b753b411a2f/research/gauss-star-u-monic-correlated-constant-twist-exact-lagrangian-count.md). Distances always mean g minus the dimension of actual Lagrangian intersection. Conditional on that verified block normal form; these are first-kernel metagraphs, not complete rational chain counts.

Write D_j for the binary symplectic dual polar graph on all Lagrangians in dimension 2j (edge = intersection dimension j-1), D_0 a point. |D_j|=product_{i=1..j}(2^i+1), degree 2(2^j-1) (each hyperplane in a Lagrangian has exactly two alternative extensions).

## The c=0 scalar blocks

In Gauss's block C(p,q) with p pair groups and q RS planes, projection is in F2^p plus the even hyperplane E in F2^q, and its projected RS subspace must be dot-isotropic. For q=0,1 this is simply D_p; for q=2 it is D_(p+1), since the even line is isotropic. Indeed if projected Lagrangian U lies in a fixed linear space V then the full Lagrangian contains the fixed horizontal ann(V), and quotienting by that space identifies its graph with the full dual polar graph of rank dim V. The original distance is preserved.

At q=4, E has dimension three, with radical the all-ones line r. Its three maximal isotropic planes E_i meet in r. Thus the entire block graph is exactly three copies of D_(p+2) glued along their same D_(p+1), with no edges between the exclusive parts of different copies. For the absence of cross-edges: neighboring Lagrangians have projected spaces either equal or nested with dimension difference one. If not nested and not equal, their common projection has dimension at most min(d,d')-1, and their common horizontal dimension is n-dim(U+U'), forcing intersection ≤n-2. An exclusive projection in V_i cannot contain or be contained in one exclusive in V_j. Therefore all inter-petal paths meet the common core. This is a literal graph amalgam.

For p=3 the census is 3*75735-2*2295=222615. Each exclusive vertex has precisely one core neighbor: restrict its graph to U∩(F2^p⊕r), a hyperplane since V_i/(F2^p⊕r) has dimension one. The core induced degree is 30, degree in each whole petal 62, full degree 30+3*32=126. Each petal has 73440 exclusive vertices, each with internal degree 61. The exact four-state simple-random-walk lump is core plus three petals. Core goes to itself with 30/126, each petal 32/126; each petal stays with 61/62, exits to core with 1/62. Hence exit time is geometric with mean 62 from *every* exclusive vertex. The sector contrast eigenvalue is 61/62 (multiplicity two), the aggregate nonconstant eigenvalue 30/126-1/62. No assertion that these exhaust the full spectrum or optimize mixing. The same exit mean is 2^(p+3)-2 at arbitrary p.

Distinct scalar label classes form orthogonal independent factors; their distance-one graphs multiply by Cartesian product. Thus Gauss's five c=0 counts have exact graphs:
- 222615: three D5 glued on D4, 6,974,505 edges.
- 5265: D3 Cartesian (three D2 glued on D1), 54,270 edges.
- 2025: D2 Cartesian D3, 20,250 edges.
- 405: D1^3 Cartesian D2, 2,430 edges.
- 27: D1^3=K3 Cartesian K3 Cartesian K3, 81 edges.

Comparison degree histograms: respectively 62^220320,126^2295; 20^4860,28^405; 20^2025; 12^405; 6^27. Independent projected-subspace enumeration over F2^(p+q), with all dot constraints and graph lift multiplicities, reproduces each histogram: for each U of dimension d, let s=dim admissible one-vector extension space (all z with self-dot zero and dot(z,u)=0). The degree is (2^d-1) downward, same number of rank-one symmetric-form changes in the fiber, and (2^(s-d)-1)*2^(d+1) upward, simplifying to 2^(s+1)-2. Weight by 2^binom(d+1,2), convolve degree histograms over scalar classes.

## The c nonzero case

The three equal-ABC choices consist of three distinct simple multiplicity Lagrangians in the four-copy simple sector (the three matchings), times seven residual nilpotent choices. Distinct multiplicity Lagrangians intersect along the common all-one line in F2^4, hence tensoring with the 2-dimensional simple module gives distance two, not one. The seven residual vertices are three D1=K3 sharing their one vertical root; all non-identical vertices have distance at most two. Consequently the 21-vertex distance-one graph has three disjoint triangle windmills. The graph at distance at most two is K3 Cartesian K7 (each factor alone can change, a simultaneous change costs at least three). For the exactly-two-equal case the simple sector has one option and the residual graph is K3. These facts distinguish the u-normalization's 21/3/0 from the x-normalization's 12/2/0.

## Three archive draws
- [October AP square-sum/Berggren triangles](../05-knowledge/results/ap_square_pythagorean_20261019.md) builds literal friendship subgraphs; here the same windmill gluing becomes exact because projected inclusions forbid every cross-petal one-edge move.
- [October marked tournament order-join composition](../05-knowledge/results/tournament_composition_classification_20261026/metagraph/RESULT.md) distinguishes the product of actual moves from the product of counts; the orthogonal decomposition here similarly yields a true Cartesian product, not an identification with a tournament class graph.
- [Moore57 pooled switch sketch](./ramanujan_moore57_universal_pooled_switch_sketch.md) separates rank-one difference changes from pooled aliases; here rank-one symmetric matrix changes are precisely same-projection edges, not a surrogate for all moves.

Next: derive the spectrum inside each dual polar petal and decide if the exact 61/62 contrast is the full chain's limiting eigenvalue. The graph is for arithmetic invariant Lagrangians under the stated source model, not the ordinary tournament metagraph or a proof of an Erdős conjecture.
