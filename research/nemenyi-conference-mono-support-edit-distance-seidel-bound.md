# Conference monochrome supports have a square-root-sized mixed-vertex distance

2026-12-23. The equality case in the Goodman conference-graph palette dictionary has stronger quantitative separation than the one-class erasure threshold. Consider two conference graphs G,G' on the same n=4k+1 named vertices with parameters (4k+1,2k,k−1,k), k≥3. Let H(G) be the set of all monochromatic triples in its red-edge/blue-nonedge coloring. Identify G and its complement, since they have the same H.

Define m0 as the smallest integer m≥3 satisfying both m(m−1)≥2n and

    n ≤ 1 + 2 floor((m−1)/2) (m−2).

**Theorem.** If G' is neither G nor its complement, their colorings differ at at least m0 mixed vertices (vertices having both flipped and unflipped incident pairs), and

    |H(G) symmetric difference H(G')| ≥ 2 m0 (k−1)        (k=3,5 or k≥7),
    |H(G) symmetric difference H(G')| ≥ 2 m0 (k−2)        (k=4,6).

In particular the monochrome support code has distance Ω(k^(3/2)), substantially larger than its local edge-isolation threshold k−1. The bound is unconditional for conference graphs; no existence or classification of conference graphs at every order is assumed.

## Seidel equation and support of changed vertices

Let A,A' be red adjacency matrices, S=J−I−2A and S'=J−I−2A'. Strong regularity gives A²=kI−A+kJ, A1=2k1; hence S1=0 and S²=nI−J, equally for S'. Let D=A'−A. Then D1=0, entries are −1,0,1, and

    SD+DS−2D²=0.

At a nonmixed vertex all incident pair bits either flip or do not flip. Two such vertices cannot have opposite statuses, since their mutual pair has only one flip status. Complement G' if necessary so every nonmixed vertex has NO incident flips. Then D is supported on the mixed vertex set M, size m. If no nonmixed vertex exists the same support statement is trivial.

For any nonzero column x of D, x sums to zero (D symmetric), its support is inside M, and Sx is also supported there: on any outside row SD=0 by the displayed equation since both DS and D² have zero outside rows. Thus

    ||Sx||² = x^T(nI−J)x = n ||x||².

Let r=|supp x|. All nonzero entries of x are ±1 and sum zero, so r is even. The diagonal of D is zero, thus r≤m−1. At a supporting row of x, |(Sx)_i|≤r−1 because S has zero diagonal and ±1 elsewhere; at each of the other m−r mixed rows it is at most r. Summing gives

    n r ≤ r(r−1)^2 + (m−r)r²,
    n ≤ r(m−2)+1 ≤ 2 floor((m−1)/2)(m−2)+1.

In addition, SD=-DS+2D² makes im D invariant under S. On the image, S²=nI, so S_M has rank(D) eigenvalues of magnitude sqrt(n). Consequently m(m−1)=tr(S_M²)≥n rank(D)≥2n (a nonzero symmetric zero-trace matrix cannot have rank one). Hence m≥m0. This also implies every changed column has at least (n−1)/(m−2) nonzero entries, so the flip graph incurs an additional local degree charge, not merely a bound on its support size.

## From mixed vertices to global triangle distance

At any mixed vertex, the number of flipped red incident pairs equals the number of flipped blue incident pairs, because A and A' have equal degree and there are 2k edges of each color. For every mixed vertex BOTH colors therefore have nonempty flipped and unflipped incident sets.

The old red-neighbor graph on the 2k red neighbors is (k−1)-regular; the analogous blue-neighbor graph is also (k−1)-regular. A cut of this neighborhood with smaller side j≤k−1 has at least j(k−j)≥k−1 crossing edges. If each side has k vertices, crossing count t equals twice the number of missing edges on either side (each vertex has degree k−1). The side has a clique of size at least k−t/2 since deleting one endpoint of each missing edge leaves a clique. Adding the central vertex gives a clique of size at least k+1−t/2 in G. The conference graph clique bound is sqrt(n), also valid in its complement: apply the centered-indicator Rayleigh bound to an independent set of the complement, whose degree is 2k and smallest eigenvalue (−1−sqrt(n))/2 (from A²=kI−A+kJ). Therefore t≥2(k+1−floor(sqrt(n))). Together with the previous cut calculation, t≥k−1 for k=3,5 or k≥7 and at least k−2 for k=4,6.

Each crossing edge of the red neighborhood is exactly an old red mono triangle with one flipped root spoke and one unflipped root spoke. Such a triangle no longer is monochromatic. Across all mixed vertices each old mono triangle that ceases to be mono is counted exactly twice, because its three pair flip bits are nonconstant and the triangle has exactly two differing adjacent pairs. The same holds for blue. Thus the number of lost monochrome triples is at least m times the relevant cut bound (two colors and division by two). The two supports have equal size, so symmetric difference is twice this loss.

This proves the theorem. It exploits regularity of BOTH candidate colorings; merely coloring an incomplete mono support without requiring conference parameters need not achieve comparable distance.

## Rank-two arithmetic carrier

If rank(D)=2, a particularly rigid structure follows. A real symmetric rank-two matrix with zero diagonal has one positive and one negative eigenvalue (trace zero). Express D as a difference of two rank-one outer products; the zero diagonal forces equality of the absolute two coordinates at every site. Hence its nonzero rows split into two disjoint isotropic types U,V. Within either type entries vanish and between them the entries factor; since all nonzero entries are ±1, the cross rectangle is u_i v_j for sign vectors u,v. Every entry across U,V is nonzero, and D1=0 forces both signs to be balanced. Write U,V also for their even cardinalities a,b. The mixed set is exactly their union under the normalization above.

On changed cross pairs S=-1 or +1 equals D (with the convention D=A'−A, red additions were originally nonedges and hence S=+1). Thus S restricted to the span of the two sign vectors (which is im D) in their normalized bases has offdiagonal entries +sqrt(ab). The diagonal entries x,y are integral eigenvalues of the two on-support signed row restrictions: they are signed sums of a−1 and b−1 terms respectively, so each is odd and |x|≤a−1, |y|≤b−1. Since this two-dimensional restriction squares to nI and has nonzero offdiagonal, x+y=0 and

    n = x² + ab,    a,b positive even,    |x|≤min(a,b)−1,    m=a+b.

This is a necessary rank-two trade certificate, not sufficient. For example n=13 forces m≥8 for rank two; n=17 also m≥8; n=29 forces m≥16 (the only admissible factor pair of n−x² is 2,14 up to swapping). The rank-two carrier is literally an odd square plus an even rectangular product, a refinement of the mixed-vertex spectral scale. If no such small rectangle exists, any trade at the relevant support bound must have rank≥3; the trace inequality then increases accordingly.

## Consequences

Within the conference class, fewer than half the displayed distance errors (arbitrary insertions or deletions counted individually) cannot hide which support was observed. For pure erasures of a support, two distinct candidate conference supports cannot agree with the retained set if fewer than m0(k−1) marks have been erased for k=3,5 or k≥7 (use the corresponding k−2 for the exceptional small orders). This is a stronger uniqueness promise than generic coloring of an incomplete triple bank.

Three archive bridges: [October graph-Pythagorean conference distinction](https://github.com/eliottcassidy2000/math/blob/77fd84512ed2d39a10a4aac1c3d34052e066a376/05-knowledge/results/graph_pythagorean_20261018_synthesis.md) keeps ordinary conference graph separate from arbitrary conference Seidel matrices; [Gilbreath crown–Golay nested line graph](https://github.com/eliottcassidy2000/math/blob/77fd84512ed2d39a10a4aac1c3d34052e066a376/research/gilbreath-crown-golay-nested-rome-and-line-graph.md) supplies the marked neighborhood-transfer viewpoint; [December tournament dictionary edit spectrum](https://github.com/eliottcassidy2000/math/blob/77fd84512ed2d39a10a4aac1c3d34052e066a376/05-knowledge/results/tournament_dictionary_edit_spectrum_and_hamilton_bridge_20261211.md) distinguishes actual named edits from equality of scalar statistics. This is a spectral distance theorem for a special equality class, not a proof of unrestricted Erdős #151.
