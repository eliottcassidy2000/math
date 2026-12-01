# Moore zeros, the odd-cycle alphabet, and the centered Seidel triangle

## 1. An exact zero-set function, not a polynomial that assumes 57

For each integer degree d≥2 and radius r≥1, let n=1+d Σ_{j=0}^{r−1}(d−1)^j. For each simple d-regular graph on n sites let P_j count nonbacktracking walks of length j (P₀=I, P₁=A), and define
$$
D(d,r)=\min_A\left\|\sum_{j=0}^{r}P_j(A)-J\right\|_F^2.
$$
The regular graph search space is finite and nonempty; for example cyclic step pairs and, for odd d, the antipodal step make a regular graph. A zero means one nonbacktracking route of length at most r to every destination, including the null route to oneself. Conversely, if the diameter is at most r, the row contains at least one route to each destination and the Moore-order row sum leaves no repeats. Thus this is a genuine exact zero detector that is not defined by guessing whether 57 exists.

Radius one is the complete-graph boundary. At radius two, D(d,2) vanishes at 2,3,7 and possibly 57. For r≥3 only the odd cycles remain, by [Damerell](https://doi.org/10.1017/S0305004100048015). The classical radius-two spectral filter follows from A²+A=(d−1)I+J: the centered eigenvalues are (−1±t)/2, where t²=4d−3, and their multiplicity difference is d(d−2)/t. For d>2, irrational t would make their multiplicities equal by conjugacy and violate trace zero. Thus t is an odd integer dividing d(d−2). Since 16d(d−2)=(t²+3)(t²−5), we get t|15. This yields d=3,7,57. The polynomial (d−2)(d−3)(d−7)(d−57) is therefore a **candidate** filter, not the exact zero set. [Hoffman–Singleton](https://doi.org/10.1147/rd.45.0497)

At d=2 the entire radius ladder consists of C_(2r+1). The shift |C|−2=2r−1 is a bijection with the positive odd alphabet (including the radius-one boundary C₃). On this reading Chan–Pak's gaps 7 and 21 are C₉ and C₂₃, which exist without exceptions on the graph side. The higher-degree graphs add symbols at radius two rather than deleting symbols from the cycle ladder. There is a more local tie, but the observables must not be confused: the [marked Petersen star](../chanpak_petersen_star_aliquot_gap_20261130/README.md) gives packing weights 7 and 21 before completion; Hoffman–Singleton has 21 pairs of branches at a root, each with six crossing leaf contacts. The actual full-square zero for each Moore graph has nothing to do with its ordinary tournament Hamiltonian count.

## 2. A gap above zero that does not assume a reference Moore graph

At radius two write F=A²+A−(d−1)I−J, n=d²+1. The [prior energy identity](../moore57_metagraph_seams_20261124/moore57-multiedit-energy.md) becomes
$$
\|F\|_F^2=12T+8Q,
$$
where T and Q count triangles and ordinary (not necessarily induced) quadrangles. In each unordered pair the direct-or-two-step route count is w=A_uv+(A²)_uv; F_uv=w−1. The regular row sum is n−1 for the off-diagonal w, so one can replace the sum of squares of w−1 by the sum of w(w−1). A triangle contributes 12 to the latter sum over ordered pairs, and a square contributes eight.

**New lower gaps.** If F is nonzero, then 6T+4Q≥d+1. If the graph is triangle-free, the stronger d≤2Q holds. So a nonzero candidate at d=57 has energy at least 116, or at least **232 (29 squares)** in the triangle-free setting. These are necessary screens, not claimed optimal energy minima or a nonexistence proof.

Let S be the support of the rows of F and s=|S|. Its rows sum to zero and have zero diagonal. An active row has a positive entry and a negative entry, and every negative entry is −1. Let l_v be its number of negative entries. Then
$$
s \le \sum_v l_v=\sum_{u,v}(F_{uv})_+\le6T+4Q=:L,
$$
since (w−1)_+≤binom(w,2), and the ordered-pair route collision count is 6T+4Q. Every triangle or square vertex belongs to S, by using an adjacent triangle pair or opposite square pair. Since F commutes with A, at any vertex z outside S the column equation (AF)_{zv}=0 holds. For any x with F_xv>0, **each outside neighbor of x must therefore be a common neighbor of x and some negative partner y of v**. Each such y can account for at most one outside vertex, because two common neighbors would give a square containing outside vertices. Inside S, x misses at least one other active vertex by its negative row entry. Hence d≤s−2+min l_v≤s−2+L/s≤L−1, using 1≤s≤L.

Here is the extra triangle-free argument. Write q_v for the number of squares at v, so l_v≤q_v. Each active site lies on a square. For any x in S,
$$
d_S(x)\le Q+q_x .
$$
Count its inside neighbors from the squares containing x first (at most 2 per square). Any other square supplies at most one *new* neighbor: if x sees two of its sites, they are opposite, and each of them already lies on a square containing x. If each active site lies on at least two squares, s≤2Q; the general estimate sharpened with L=4Q gives d≤s−2+4Q/s≤2Q, using 4≤s≤2Q and the maximum at an endpoint.

Otherwise choose a site x on exactly one square, and let v be its opposite there. The outside budget from row v gives d≤Q+1+q_v≤2Q+1. To exclude equality, suppose d=2Q+1. Every square then contains v and d_S(x)=Q+1. Besides its two original square neighbors, x gets one distinct new neighbor from each other square. That new neighbor must be opposite v in its square: x cannot have a third common neighbor with v without lying on another square. If any two of the other squares shared a neighbor of v, that site and x would share their two distinct new opposite vertices, making another square at x. Nor can a new square reuse one of v's original two neighbors (that would make a triangle with x and the new opposite vertex). Thus v has 2Q different neighbors in S and exactly one outside. Row x has precisely one positive entry, at v, and one negative entry, at y, both of unit magnitude. Commutation forces v and y to have the same outside neighborhood. So y also has 2Q inside neighbors. Each square supplies at most two of these; equality requires every square to supply two, with no neighbor counted twice. If a square omitted y, those two contacts would force another square containing y and reused neighbors. Hence every square contains y as well. But v and y then either are adjacent, making a triangle with their outside neighbor, or are opposite in a square, making another square with that outside neighbor. Both are impossible. This proves d≤2Q.

## 3. The 3–4–5 triangle extends to 5–12–13 and 15–112–113

The [previous Petersen/Kuratowski triangle](../graph_pythagorean_20261018_synthesis.md) computed the ordinary Seidel spectral radii of Petersen, K₅, K₃,₃ as 3,4,5. Combine that with the exact same polynomial that filters the Moore degrees. For a Moore graph G of degree d and order d²+1, set S(G)=J−I−2A. On the mean-zero space its eigenvalues are ±t, where t²=4d−3. On constants its eigenvalue is d(d−2). Consequently the **centered** Moore radius and the two ordinary radii from complete and complete bipartite graphs give
$$
\big(\rho(S(G)|_{\mathbf1^\perp}),\;\rho S(K_{2d-1}),\;\rho S(K_{d,d})\big)
=(t,2d-2,2d-1).
$$
This is Pythagorean because (2d−1)²−(2d−2)²=4d−3. For degree greater than two, t is odd and these are primitive triples (the latter two entries are consecutive). Equivalently these are Euclid's consecutive-parameter triples with parameters (t+1)/2,(t−1)/2.

| Moore degree | centered leg | complete-graph leg | bipartite hypotenuse |
|---:|---:|---:|---:|
| 3, Petersen | 3 | 4, K₅ | 5, K₃,₃ |
| 7, Hoffman–Singleton | 5 | 12, K₁₃ | 13, K₇,₇ |
| 57, conditional | 15 | 112, K₁₁₃ | 113, K₅₇,₅₇ |

The centering is essential. The exact difference of squares between the constant and centered Moore eigenvalue magnitudes is (d−3)(d−1)(d²+1); thus only at Petersen among degrees d≥3 are they equal. This explains why the earlier uncentered 3–4–5 match works at its root but cannot be repeated verbatim on Hoffman–Singleton. It gives a spectral extension, not a K₁₃ or K₇,₇ minor theorem. The [older flow construction](../petersen_kuratowski_flow_triangles_20261128/README.md) is a complementary, stricter statement: Petersen contracts to K₅ and a vertex deletion suppresses to K₃,₃, but the exact marked 3–4–5 energy occurs at the latter exit, not the former.

Run `python3 verify.py` for actual Petersen and Hoffman–Singleton zero matrices, the odd radius ladder, defect-load identities on small regular controls, and the three spectral triples.
