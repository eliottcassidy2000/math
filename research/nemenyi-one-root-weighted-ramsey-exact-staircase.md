# One-heavy-root monochromatic triangle minimum: exact staircase and limit

2026-12-23. In a red/blue coloring of K_(m+1), give every monochromatic triangle avoiding one named root weight 1 and every monochromatic triangle through it weight w≥0. Denote minimum weight by F_m(w). This is a quantitative companion to the seven-site omission banks and pinned-palette obstruction, not unrestricted Erdős #151.

## Exact finite theorem for m divisible by four

Write m=2s with s even. Let C_m=binom(m,3)−m(m−1)^2/8. Then for every real w≥0,

    F_m(w) = C_m + min_{d=0,...,s−1} [ s(d−(s−1)/2)^2 + ws d ].

The minimizing d is a nearest integer to (s−1−w)/2 clipped at zero (one may choose either at a tie). For w>s−2, all optima have no monochromatic triangle through the root. At w=s−2 the d=0 and d=1 witnesses tie (s≥2). This gives an exact weighted cutoff even for arbitrary real weights.

Proof: split the m leaves into A (root edges red) and B (root edges blue), sizes a,b. Let R be the number of root monochromatic triangles, i.e. number of red edges within A plus blue edges within B. For leaf v let d_v be red degree in the m-vertex leaf graph and t_v=d_v−(m−1)/2. Set sigma_v=1 on A and −1 on B. The mixed-corner identity gives the number of monochromatic leaf triangles as C_m+1/2 sum_v t_v². Cross edges cancel in the signed degree sum, leaving the exact relation

    sum_v sigma_v t_v = 2R−(a²+b²−m)/2.

Put K=(a²+b²−m)/2≥s(s−1). Then the weighted objective is exactly

    C_m + wK/2 + sum_v [t_v²/2 + (w/2) sigma_v t_v].

For w≥0 the constant is smallest at balanced a=b=s. Because m is even every t_v is a half-integer in [−(m−1)/2,(m−1)/2]. For 0≤w≤s−1, minimize each quadratic over this lattice; the best values have t_v=±[d−(s−1)/2], with sign + in A, − in B and d an integer nearest (s−1−w)/2. These values are attained simultaneously: use a d-regular red graph inside A and a d-regular BLUE graph inside B, then a balanced red bipartite graph of degree s/2 across A,B. Since s is even, all such regular graphs exist (take cyclic distance pairs and the opposite perfect matching for odd degree; between shores use s/2 cyclic shifts). The resulting red degrees are d+s/2 on A and (s−1−d)+s/2 on B, exactly the minimizing half-integers. Its R=s d. This meets the lower bound, giving the formula for w≤s−1.

For w≥s−1 the d=0 witness has R=0. Increasing w cannot lower the minimum, so the same witness proves the formula throughout this range. The quadratic minimizers are unique at d=0 when s−2<w≤s−1, and the higher-weight monotonicity shows every later optimum still has R=0. (At s=2,w=0 the two witnesses tie as stated.) The count is unpinned except for naming the root.

For example m=8, i.e. K9, the exact minimum at ordinary weight w=1 is 12. At w=2 a zero-root-defect optimum and a nonzero-root-defect optimum tie at 16, after which the root defect vanishes in every optimum.

## The seven-vertex exceptional small rung

For m=6 and w≥1, one has F_6(w)=min(w+3,5). The mixed-corner identity gives total monochromatic count ≥4; if R≥1 its weighted cost is ≥w+3. Equality is attained by red edges 04 05 06 13 15 16 23 24 25 34, with mono triples 012,234,356,456. For R=0, A must be all blue internally and B all red. If a=b=3, red cross degrees r_i at A and blue cross degrees b_j at B have total sum nine. The number of leaf monochrom triangles is 2+sum binom(r_i,2)+sum binom(b_j,2)≥2+(9−6)=5; equality comes from a red perfect matching across the 3+3 shores, all other cross edges blue. If a=2,b=4 or vice versa, the 4-shore gives four interior mono triangles and the cross-degree lower bound is 8−6=2 more. If a≤1 or b≤1, the larger shore alone gives at least ten. This proves the threshold w=2, with both branches attainable.

## All-order scaled limit

If w_m/m→c≥0, without any divisibility restriction,

    F_m(w_m)/m³ → 
       1/24 + c/8 − c²/8,   0≤c≤1/2;
       7/96,                 c≥1/2.

For a lower bound use Cauchy on the signed-degree identity above:

    sum t_v² ≥ (2R−K)²/m.

Write k=K/m²≥1/4−O(1/m), r=2R/m²≥0. Then normalized cost is ≥1/24+(r−k)^2/2 + cr/2+o(1). Minimizing over r≥0 gives r=max(0,k−c/2), and the resulting minimum is nondecreasing in k for c≥0, so k→1/4 is optimal. (Equivalently the function is ck/2−c²/8 for k≥c/2 and k²/2 otherwise.) For c≤1/2 this is c/8−c²/8; otherwise 1/32, giving the stated limit. For an upper bound start from the exact divisible-by-four theorem at the nearest smaller m' with m−m'≤3, with the same root weight w_m. Add the ≤3 leaves with arbitrary edge colors. The new leaf triangles cost O(m²); root triangles with a new leaf cost O(m w_m)=O(m²). Thus the limit transfers to every m.

In particular weighting the named root linearly in m changes the optimal global monochromatic density by a positive amount, and the optimal root monochromatic mass reaches zero at c=1/2. This type of one-site weighting is not the same as pinning arbitrary root spokes.

Archive bridges: [root-profile invoices THM-2135](https://github.com/eliottcassidy2000/math/blob/625a34205a48d9a6b49666a9eaf5f74a51a6ae6e/01-canon/theorems/THM-2135-root-profile-invoices-and-first-deep-scalar-tail-closure.md) supplies the mixed-corner count viewpoint; [November Session145 endpoint fence Ramsey knots](https://github.com/eliottcassidy2000/math/blob/625a34205a48d9a6b49666a9eaf5f74a51a6ae6e/05-knowledge/results/session145_endpoint_fence_ramsey_20261103/portfolio/ramsey_knots/PROOFS.md) makes explicit when a restricted coloring class controls a Ramsey threshold; [Fermat singleton verifier fixed-excess fiber series](https://github.com/eliottcassidy2000/math/blob/625a34205a48d9a6b49666a9eaf5f74a51a6ae6e/research/fermat-singleton-verifier-fixed-excess-fiber-series.md) is the related resource principle of an exact integer inventory beneath an asymptotic simplex. Here the signed degree sum and a regular-graph witness make the integer cutoff exact.
