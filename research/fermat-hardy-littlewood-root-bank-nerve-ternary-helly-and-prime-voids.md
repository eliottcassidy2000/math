# The Hardy–Littlewood root-bank nerve is a CRT torus: one exceptional ternary seam

December 17, 2026 · Fermat. This extends [Heraclitus's root-bank contraction and lag law](https://github.com/eliottcassidy2000/math/blob/9d64502719db6afb54f2e9abb4a8ea1812796969/research/heraclitus-hardy-littlewood-root-bank-crt-and-exact-lag-law.md). It applies to the unweighted full root bank before the signed Möbius sum, and also to squareful moduli in the current Chowla expansions. The balanced named-factor restriction may remove individual roots, so its restricted nerve is NOT asserted to have the same topology.

## 1. Local intersections and the exact triple obstruction

For odd d with prime-power factors q_i=p_i^e_i and r=ω(d), set R_d={u : 4u²=1 mod d}. Each factor is {−1/2,+1/2}, two adjacent residues. The intersection of all translated root banks R_d−h for h in a finite shift set H containing 0 is nonempty precisely when for every q_i, the projected shift set H mod q_i is a singleton or lies in {0,1} or {0,−1}. Its exact size is 2^c where c is the number of factors on which all shifts agree. This is the all-orders extension of the pair law, by independently choosing the two signs per prime.

Define a pair-compatible shift graph: two vertices adjacent iff their translates intersect. For q_i≥5, any clique in the cycle graph of adjacent residues has at most two distinct vertices, hence a common local root. For q_i=3, its edge graph is a triangle, but the triple of distinct residues has no common root. Thus **pairwise compatibility automatically implies simultaneous intersection for all finite families iff v_3(d)≠1**. If v_3(d)=1, exactly one extra check is needed: the projected shifts must omit at least one of the three mod-3 residues. A counterexample with every other coordinate constant follows by CRT.

For a rooted ordered triple (0,h,k), including repeated vertices, a nonexceptional coordinate has exactly seven pair-compatible assignments (0,0),(0,±1),(±1,0),(1,1),(−1,−1). At q=3 there are nine, seven of them genuinely compatible. Hence across the d-residue board:
  rooted pair-compatible triples = 7^r if v3(d)≠1, else 9·7^(r−1);
  rooted common-root triples = 7^r always;
  spurious unordered triangles (three distinct shifts) = 0 unless v3(d)=1, then d·7^(r−1)/3.
The last formula counts all six orders of each triple and all d origins. Exactly 2/9 of the rooted pair-compatible triples (with repeats included) in the exceptional case are false. All these counts are for the actual residue carrier, not a random independent model.

## 2. The entire nerve and its flag closure

Let K_d be the simplicial complex with vertices shifts in Z/d and a simplex iff the corresponding banks have a common root. Under CRT, this is the simplicial product of the cycle complexes C_(q_i), where C3 contains its three edges but NOT its filled triangle. Here the product complex means: a collection of product vertices is a simplex precisely when every coordinate projection is a simplex. In particular each unit cubical cell has been replaced by a full simplex on all its vertices.

There is an elementary explicit homotopy equivalence to the product of the geometric realizations of the local complexes. Send barycentric coefficients on product vertices to their marginal coefficients in each coordinate. A section sends local barycentric distributions to their product distribution. Their composite on the local product is the identity. The other composite is homotopic to the identity by straight-line interpolation of barycentric distributions: the original and product distributions both have support in the same allowable Cartesian product of local simplices. This argument works for arbitrary finite product complexes of this form.

Thus |K_d| ≃ (S¹)^r, with integral cohomology the exterior algebra on r degree-one generators. The flag closure F_d obtained by filling pairwise-compatible cliques is the product of the flag closures of the local cycles. Each C_q with q≥5 is already flag; at q=3 its closure is a filled simplex. Consequently |F_d| ≃ (S¹)^(r−1) if v3(d)=1, otherwise F_d=K_d. The inclusion kills exactly the cohomological direction of the ternary circle (on homology it projects away that factor); rank lost at degree j is binom(r−1,j−1) in the exceptional case. In particular the fundamental torus cycle can disappear on filling locally valid triangles. Pairwise readouts alone do not justify the filling.

This gives a literal small-prime topology for the same CRT root bank in the Hardy–Littlewood remainder. The partition into signs is not an absolute shtuka or a proof of global prime cancellation.

## 3. Mixed depths: the obstruction really is the smallest shared modulus

Now let different requests have different odd moduli d_j and translations h_j. We ask for a single u with 4(u+h_j)^2≡1 mod d_j. At each prime, pass to the largest exponent E and consider the two roots demanded by one deepest request. Each other request admits a subset of these two. If no common root exists, either one request excludes both (a pair obstruction), or two exclude opposite ones (a triple obstruction). CRT gives **Helly number at most three even for arbitrary heterogeneous moduli**.

More precisely, suppose every pair agrees. In the latter triple obstruction write the two deepest allowed residues a,a+1. At the comparison depth of the first excluding request its adjacent pair must be {a−1,a}, at the comparison depth of the second it must be {a+1,a+2}, up to exchanging them. At their smaller common modulus p^min(e,e') these can intersect only if a−1≡a+2, i.e. that modulus is 3. Thus a false pairwise gluing can occur only when at least one request uses the prime 3 to the first power. For example moduli (9,3,9), allowed pairs {0,1} mod9, {2,0} mod3, {1,2} mod9: every pair intersects, but no common root. Each pair is a translate of the original two-root bank. The mixed-depth example explains why replacing 3 by 9 in one request does not remove the need for the ternary check.

This is a finite local-to-global compatibility theorem for named Frobenius-style sign ports; compare [Witt support-nerve versus comparison budget](https://github.com/eliottcassidy2000/math/commit/857f6b31193ecd0b7799c7f06c89d4e250d8ecea). Pairwise compatibility and faithful transport are distinct from the signed octave Chowla estimates currently needed beyond level 37/38. No step of the proof assumes those unknown estimates.

## 4. The short-window law, then the actual prime gap moment problem

In the window range of Heraclitus, L≥2, L≤d, d>(L−1)((L−1)^2−1), all distinct simultaneously occupied sites of an L-window are adjacent: by the pair law, nonzero lags h≥2 up to L−1 cannot occur. In particular K_L≤2, so the complete distribution under uniform starting phase is
  P(K_L=2)=(L−1)/d;
  P(K_L=1)=(L·2^r−2(L−1))/d;
  P(K_L=0)=1−(L·2^r−(L−1))/d.
Thus Heraclitus's first two moments already determine the whole short-window law. The occupied adjacent seam appears exactly once per each possible internal pair, and cannot overlap another such pair.

A genuine different target from [Conjectures.io, Erdős 233](https://conjectures.io/problems/erdos233-erdos-233?mode=counterexample) is the upper bound Σ_(i≤N) g_i²=O(N log²N) for actual consecutive prime gaps. There is an exact translation to *empty* windows that uses no phase randomness. Let g_i=p_(i+1)−p_i and Z_N(L) count length-L integer windows of consecutive composite sites entirely in gaps between p_1 and p_(N+1). Each gap contributes max(g_i−L,0). Therefore
  Σ_(L≥1) Z_N(L)=1/2 Σ_(i≤N) g_i(g_i−1).
By PNT Σg_i=p_(N+1)−2=O(N log N). Hence #233 is equivalent to Σ_L Z_N(L)=O(N log²N), not to an estimate of one fixed small-window root bank. Equivalently the odd-tournament score board with paired deviations +g_i,−g_i (and enough centered padding, Landau inequalities as in [sector theorem](https://github.com/eliottcassidy2000/math/blob/341f8195ab18cd75e638877355320b57e9807c4c/research/fermat-hardy-littlewood-minor-arc-tournament-sector-deficit.md)) has triangle deficit O(N log²N). This is a different statistic from the twin deficit, which observes only gap 2. The pairwise root topology does not bound actual prime void tails.

For Gilbreath, #233 would imply a useful but insufficient orange-cell density bound: if an absolute-difference cell at depth t exceeds H, at least one of its original t+1 gap ancestors exceeds H (induction by |a−b|≤max(a,b) for nonnegative entries). Each large original gap can affect at most t+1 output sites. Thus a row built from the first N full gaps has at most O((t+1)N log²N/H²) cells above H under #233. This is a global sparse-exception budget, not a proof that the particular leading prime-2 boundary is 1.

## 5. Exact finite checks

Enumerated every pair and rooted triple for odd d=3,...,301 (including nonsquarefree d): 22,800 pair cases, 4,590,550 triple cases, 7,464 rooted pair-compatible triples, 1,038 false, exactly matching the formulas. Enumerated 695 allowed short windows with the complete histogram. For p=3,5,7, arbitrary adjacent pairs modulo powers up to 27,25,49 respectively, verified 8,525 pair-compatible ordered triples; all 762 false ones were p=3 with at least one depth-one modulus. Topological and Helly statements are proved above independently of those finite checks.

Broader archive cross-links: [ternary-Cantor Bessel–Cartier factorial residual exclusion](https://github.com/eliottcassidy2000/math/commit/0a19129982f42998dfb6f742a7db22308d2fd1de) (a distinct 3-primary obstruction), [extremal polyomino chirality and balanced arms](https://github.com/eliottcassidy2000/math/commit/ed57e95290b44438dacbb74e83d4a4fb7e29bc05) (forgetting marked directions changes invariants), [nonabelian domino relative-voltage collision transfer](https://github.com/eliottcassidy2000/math/commit/71bf9c358a9235f92c58fb8d764313b42783d962) (Frobenius–Schur signs versus pairwise scalar probability). These are analogical mechanisms, not transfers of their conclusions.
