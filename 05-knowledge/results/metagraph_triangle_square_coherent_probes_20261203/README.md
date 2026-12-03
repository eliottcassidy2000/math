# Triangle–square transport and coherent probes of the full metagraph

## Read the numbers at the right layer

In the five-vertex convention of lexicographic free-pair bits (1=forward), (3,60) is a literal complement pair: 3 XOR 63=60. It goes from ordinary class code 10 to code 9 (which folds with 4). The endpoints have (directed triangles, directed 4-cycles, Hamilton paths) equal to (3,2,9) and (2,1,5). Under path reflection, its partner is (48,15); the two form one black bundle.

In the older [reset–action example](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session72_even_graph_unifying_carriers_20261026/session72-response/REPORT.md), (8,41) is a pair of **ordinary class codes**, not free tile masks. Its two physical black lines are (21,42) and (38,25). The endpoints have (3,3,9) and (4,3,13). Thus the first bundle can lose one triangle and one square, whereas the second can gain a triangle at fixed square count. Classes 8 and 10 both have three directed triangles and nine Hamilton paths, but their square counts differ. These checked readings do not depend on assuming the prompt originally intended them.

If read literally as (directed triangles, directed 4-cycles), neither numerical pair can occur in a tournament. Each cyclic triangle pair sharing an edge produces exactly one directed 4-cycle: their common arrow is u→v and the two other vertices lie on v→w→u; the arrow between those vertices gives the square. Conversely a directed 4-cycle is on a four-set having exactly two cyclic triangles, which share an arc. This follows also by inspecting the two chords against the square. Hence
\[
 C_4=\sum_e\binom{t_e}{2}\le\binom{C_3}{2}.
\]
At 3 and 8 triangles the sharp upper bounds are 3 and 28. To attain the bound for any t, take u→v, t transitive vertices w with v→w→u. The only cyclic triangles pass through the common arc u→v. This counts 4-cycles in the full tournament, not square switch templates in the graph of free pairs.

## Level 1. An exact joint triangle–square law over all ports

Let X=ΔC_3 and Y=ΔC_4 be the signed changes induced by complementing the free pairs, sampled at a uniform tiling, hence at a uniform oriented port. For n≥4,
\[
 \mathbb E X^2=(n-1)/2,\qquad
 \mathbb E XY=(n-2)^2/4,\qquad
 \mathbb E Y^2=3(n-3)(n^2-5n+8)/16.
\]
Both means vanish. These are restrictions on the arrangement, beyond triangle/square marginals at each class. They apply to the original lines before the black bundle normalization. At n=3 the same variance formulas hold and the covariance is zero.

Proof. Write x_e=±1 for the free orientation relative to forward; put f_0=1,f_{n-1}=−1, and f_i=0 for every interior vertex. For e=(i,j) write g_e=f_i−f_j and h_e=1 if j−i=3, else 0. A directed triangle indicator plus its reverse, expanded in the sign variables, has coefficient −1/4 on the product of two arrows when expressed relative to both leaving their common vertex. Complementing the free signs gives X=(1/2)∑g_ex_e.

Expand the two directions of each undirected four-cycle as indicators in the sign variables. Each quadratic term from two incident arcs has coefficient −1/8 relative to both leaving their common vertex, as exactly one undirected cycle on the four-set uses both arcs. A pair of disjoint arcs is used by two four-cycles giving opposite quadratic coefficients, so their terms cancel. The all-four-arcs term for any undirected cycle has coefficient ±1/8, with sign equal to the product of edge-direction signs around the cycle. After setting path bits to +1, the linear coefficient in C_4 on x_e is −[(n−3)g_e+h_e]/8: the h term comes from a four-cycle with three fixed path arcs and a backwards closing arc. Terms surviving the change Y have free degree 1 or 3. Thus
\[
 Y=\tfrac14\sum_e[(n-3)g_e+h_e]x_e+
    \tfrac14\sum_{S}\epsilon_S\prod_{e\in S}x_e ,
 \quad \epsilon_S=\pm1,
\]
where S runs over the free three-edge paths of four-cycles containing exactly one fixed path arc. The coefficient sign in the second sum is the negative of the sign product around the cycle. No two such cycles give the same support: a three-edge path has unique closing pair.

The number of these cubic supports is (n−3)(n²−7n+13). Indeed, let A_j sum the binomial number of j selected fixed edges over the undirected four-cycles. Then A_1=(n−1)(n−2)(n−3); adjacent pairs of fixed edges are in one cycle per fourth vertex and disjoint pairs lie in two cycles, giving A_2=2(n−2)(n−3); and A_3=n−3. Take A_1−2A_2+3A_3. Orthogonality on the free cube, with ∑g²=2n−2, ∑gh=2, and ∑h²=n−3, proves the laws. For blue moments identify each variable with its reflection partner, cancel even powers, combine monomials with equal supports, and apply orthogonality on the smaller cube. Black moments follow by subtracting the blue totals. The script cross-checks that rule directly by summing over every tiling through order 7.

One structural distinction: the entire triangle change lives in the linear part. The square change has genuinely new cubic information on the unrestricted cube, with residual variance (n−3)(n²−7n+13)/16 after reading **all linear** free-sign probes in the orthogonal-projection sense. This is a variance statement about a linear projection, not a bound on nonlinear recovery.

## Level 2. The full score-sector family, with black as well as blue

As before, r_i is free outdegree minus free indegree, φ changes r to −r, and chart reflection τ sends r to −rev r. A score sector is a pair of opposite vectors, optionally bundled with its reflected pair for black orbits. Split black orbits according to the symmetry of their score vector:

- Generic: rev r≠±r. Matching on one signed sector determines the other by reflection.
- Anti-palindromic: rev r=−r. Reflection preserves each sign. Match the two-point τ-orbits across signs; the two alignments are indistinguishable after folding class labels.
- Palindromic: rev r=r. Reflection interchanges signs. Identifying minus ports with plus ports by τ reduces matching to a fixed-point-free involution on the plus ports.

This also gives an all-order color count without recognizing any tournament class. Write
\[
 P_H(\mathbf z)=\prod_{ij\in H}(z_i/z_j+z_j/z_i).
\]
The count P of tilings with palindromic r is the constant term after imposing z_rev(i)=z_i^{-1}, and A for anti-palindromic r uses z_rev(i)=z_i. A middle coordinate may be set to 1: in the anti-palindromic test its divergence then vanishes by total sum zero. Since no r=0 occurs in a path chart of order at least 3, these populations are disjoint. If B=|Fix τ| and N=2^m, the black orbit counts (generic, palindrome, anti-palindrome) are ((N−P−A)/4,P/4,(A−B)/4).

Already at order five, in the generic sector with positive r=(1,−2,0,0,1), literal masks 6 and 35 differ by reversal of the single fully free triangle on {0,2,4}. Their paired lines make one black loop at class 12 and another at class 41 (ordinary canonical codes, both self-converse). Abstract cross-matching instead makes two black links from 12 to 41. All class score margins stay fixed. Both nodes have four triangles, but class 12 has four squares and class 41 three. The swap changes the square-jump histogram while preserving the triangle-jump histogram.

## Level 3. Reconstruct using coherent views, not independent marginals

For a wedge formed by incident free edges, let b(x) compare signs of the two fixed lexicographic arrow bits. This is invariant under φ. A panel of k wedge positions returns the unordered pair of **whole words** (b_i(x)) and (b_i(τx)); it must not sort each position independently. The black ambiguity above is invisible to *every* wedge when the two views are marginalized separately. With wedges (02,03) and (03,13) its whole words are {00,11} versus {01,10}.

Within a fixed score sector and panel value, abstract rewiring is still possible. On two-sided sectors, two actual line-orbits can cause a change precisely when their positive labels differ and their negative labels differ. In a palindromic black sector, check both other pairings of the endpoints of two actual pairs. If neither swap changes class adjacency for every pair of lines, every four-port union of two pairs must be monochromatic or 3+1. If one pair is mixed, all others must be monochromatic of the same one of its colors; and if none is mixed all are monochromatic of the same color. Thus at most one exceptional port can occur and the entire arrangement is forced. This proves the pair test is complete for all four types, not just sufficient to detect some rewires.

For each conflicting pair of true lines, the possible alignments of the two view words are direct or crossed. To separate the pair, a panel must hit a wedge disagreement under each alignment, giving two hitting-set obligations. Conversely if the panel hits every such obligation, no remaining within-group pairing can change the colored folded adjacency. The audit runs complete branch-and-bound and verifies the following for exactly this invariant measurement model:

| n | Blue | Black generic / palindromic / anti-palindromic | Conflicting pairs | Blind to every separately marginalized wedge | Minimum coherent wedge panel |
|---:|---:|---:|---:|---:|---:|
| 3 | 1 | 0 / 0 / 0 | 0 | 0 | 0 |
| 4 | 2 | 1 / 0 / 0 | 0 | 0 | 0 |
| 5 | 8 | 11 / 1 / 0 | 1 | 1 | 2 |
| 6 | 32 | 215 / 9 / 16 | 136 | 0 | 3 |
| 7 | 256 | 7758 / 98 / 208 | 56394 | 303 | 7 |

This counts the entire two-color folded arrangement, not hidden individual pairings or unmerged sheet choices. The 56394 checks at seven reduce to 1076 distinct alignment obligations. The definitions intentionally distinguish exact coefficients, coarse marginal inventories, and full class reconstruction; they do not claim an all-orders bounded panel.
