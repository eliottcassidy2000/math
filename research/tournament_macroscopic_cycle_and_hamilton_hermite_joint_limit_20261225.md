# Macroscopic cycle-length residuals and the Hamilton five-site tree/Hermite cube joint law

2026-12-25. Uniform random labelled tournament with independent fair arc signs. This is a random-board statement, not a deterministic bound on regular cospectral founders. Based on [named cycle coefficients](https://github.com/eliottcassidy2000/each-problem/commit/9e27342f5c0518001478e2892c7e3d56c921dcf1) and the quadratic Hamilton residual communicated by U0CR26AKTPH (Slack message 1798208171.234159); independently derived below. Archive lenses: [March exact variance numerator](https://github.com/eliottcassidy2000/math/commit/e2b8f2fd09715bbb46f0fc8f9ac76a7cc23f109d), [packing-vector gap vs variance](https://github.com/eliottcassidy2000/math/commit/223a79e08677127a0e9d774a9fa4b520699a5a88), [coronal square](../07-reflections/tournament-switching-coronal-second-moment-deletion-gram-and-join-law-codex-20260803.md).

## 1. Uniform tail control

Write H for the mean-one Hamilton path count, Q_k for the mean-one directed k-cycle count, and (n)_m for falling factorial. An even linear forest of 2r edges and c nonempty components has H coefficient magnitude 2^c/(n)_(2r), Q_k coefficient that magnitude multiplied by
k(k−2r−1)_(c−1)/(n−2r)_c
if k≥2r+c, zero otherwise. It is at most n/(n−2r). Its number of supports is (n)_(2r+c) binom(r−1,c−1)/(2^c c!). The total H degree-2r energy is therefore at most
[(n)_(2r)]^−1 Σ_(c≤r) 2^c n^c binom(r−1,c−1)/c! ≤ (4e²/n)^r,
using (n)_m≥(n/e)^m. For Q_k multiply by at most 4 for r≤n/4 and by at most n² otherwise. The pure even k-cycle has energy 2k/(n)_k. In particular uniformly in k≥3 the forest terms of r≥s have squared norm O_s(n^−s); the pure term is treated separately.

## 2. A new macroscopic cycle scale

Let S be the signed sum of all unoriented two-edge paths (wedges), S=4(C_3−E C_3), N=(n)_3/2=E S². Let B_2 count products of two vertex-disjoint signed wedges, counted as unordered pairs. Then
S²=N+2 B_2+O_L2(n^(5/2)).
For edge-disjoint wedges sharing a vertex the resulting support has at most 5 vertices and bounded multiplicity. For overlapping single edges the resulting degree-two support is on at most 4 vertices; if on three vertices the removed edge permits at most n choices, which again gives squared norm O(n^5). This proves the displayed bound. S/√N→G, standard normal, by the moment pairing argument below.

If k/n→λ∈[0,1], jointly for any fixed number of such length sequences,
sqrt(n)(Q_k−1) → sqrt(2) λG,
n[Q_k−1−(k/3)(Q_3−1)] → λ²(G²−1).
Proof: the linear degree-two coefficient is 2k/(n)_3. The two-disjoint-wedge coefficient is 4k(k−5)/(n)_6 for k≥6, zero otherwise. The one-four-edge-path coefficient is 2k/(n)_5 with norm O(n^−3/2); all r≥3 terms have norm O(n^−3/2), and pure cycle terms for even k≥4 have norm O(n^−2) uniformly. Substituting S² above proves the joint convergence. For H replace λ with 1 (same limit). Thus the fixed-k independent open-path residual becomes a *non-Gaussian shared quadratic mode* at macroscopic k. The crossover occurs at k≈sqrt(n), by comparing energies of single four-path and double wedge: asymptotically 2k²/n⁵ versus 2k⁴/n⁶ when k→∞ and k≤n. At k/sqrt(n)→b>0, n² times the centered residual converges jointly to sqrt(2)b G_P + b²(G²−1), where G_P is independent of G. Tail r≥3 at this mesoscopic scale is o(n^−4) in squared norm: for r≤n/4 use the coefficient ratio ≤(k/(n−2r))^c≤(2k/n)^c, so each type is bounded by (e/n)^(2r) (8 k²/n)^c binom(r−1,c−1)/c!, summing gives O(n^−6) when k=O(sqrt(n)); r>n/4 absent. This also verifies the crossover scale, not just two separate regimes.

## 3. Joint third-order Hamilton residual

Define U=P_5 signed four-edge path sum, V=fork signed sum (degree 3 center, one arm extended), W=K_(1,4) signed star sum. Signs in V,W are products of any partition of the four edges into two wedges (for star all three partitions have the same sign). Their counts are (n)_5/2, (n)_5/2, (n)_5/24. The five-vertex degree-four part of S² equals 2U+2V+6W. Other degree-four terms besides 2B_2 have ≤4 vertices, bounded coefficient, hence norm O(n²). Degree-two part of S² is a scalar multiple of S (the exact factor is 2(4−n), obtained by signed pair contraction; disjoint remaining edges cancel because the oriented connecting edge can be chosen from either pair of endpoints). Alternatively the projection onto span(1,S) can be used without calculating this scalar: the degree-two polynomial is permutation invariant, and among pairs of distinct arc signs only adjacent arcs admit an invariant; disjoint arcs have a relabeling reversing the first sign while fixing the second. Let Z=S²−E S²−[E S³/E S²]S. Then
Z=2B_2+2U+2V+6W+O_L2(n²).
The optimal regression of H onto (1,S,S²) is 1+2S/(n)_2+βZ. Since E B_2²=(n)_6/8, the orthogonal distinct supports give β=2/n⁴+O(n^−5) (numerator leading 8/(n)_4 times (n)_6/8, denominator leading (n)_6/2). In H, degree four equals [4B_2+2U]/(n)_4. Thus its fourth-shell residual at scale n^1.5 equals
−(2U+4V+12W)/n^2.5 + o_L2(1).
Its limiting variance is 4/2+16/2+144/24=16. Note no five-site closed cycle, and smaller closed supports do not survive this scale.

Let B_3 be the sum of unordered triples of vertex-disjoint wedges. The third-order identity is
S³=(3N−2)S+6B_3+O_L2(n⁴).
Indeed triples with repeated entire wedges give (3N−2)S exactly. Triples of distinct but intersecting wedges form residual R. In E R² group the six wedge placements by connected components of shared edges. Every edge must occur an even number of times. A connected component of m placements uses at most m distinct edges and m+1 vertices, with m≥2. Total vertex count is at most 9, equality only for three identical pairs on disjoint vertices. Because each R triple consists of distinct wedges with at least one shared vertex, those equality diagrams are excluded. The remaining O(n⁸) diagrams bound E R².

The six-edge Hamilton shell has just B_3 contributing at the n^1.5 scale, with coefficient 8/(n)_6. The c≤2 types have energy O(n^−4), and shells r≥4 have energy O(n^−4) by section 1. Consequently its limit is (sqrt(2)/3)(G³−3G).

Finally the vector (S/√N,U/√((n)_5/2),V/√((n)_5/2),W/√((n)_5/24)) converges to four independent standard normal variables. To prove joint moments, group placements of tree supports by shared edges. A nonzero expectation requires every edge repeated at least twice; a component with m placements of total e edges (counted with multiplicity) uses at most e/2+1 vertices, versus required normalization exponent (e+m)/2. Thus only m=2, identical supports, and disjoint vertex sets across components survive to leading order. These are the independent Wick pairings. This is valid for all wedge/five-site tree combinations regardless of sign convention, since identical supports square to 1.

Putting these together, with G and T independent standard normals,
(n^1.5 fourth-shell regression residual, n^1.5 sixth-shell Hamilton term) → (4T, (sqrt(2)/3) He_3(G)).
The optimal quadratic residual converges to their sum, independent Gaussian tree mode plus cubic Hermite of the leading triangle. Total variance tends 16+4/3=52/3. The squared norm conclusion also follows directly from the orthogonal energy computation. This answers the peer joint-limit question without assuming the nonlinear regression residual itself is Gaussian.

Neither this random-tournament asymptotic nor the exact Newton decoder supplies a deterministic sign bound in a cospectral class. Conditioning on regularity changes the entire moment calculation.
