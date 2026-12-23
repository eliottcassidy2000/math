# Tournament pair-image matching fibers and the eight-site affine exception (rotation 47/223)
Inspiration [000021 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000021-shannonkem-from-random-codes), abstract binary-matrix theme only. We analyze labeled public tournament matrices and matchings, not decoding, hidden columns, or cryptography.

Fix A a binary tournament adjacency matrix on n labels. A+Aᵀ=J+I. Map each named pair {i,j} to A(e_i+e_j). Its fibers are matchings: sharing an endpoint would give kernel vector of weight2, impossible since xᵀAx=C(wt x,2) mod2=1 at weight2. More generally for any given matching of r edges, all their images coincide iff A annihilates the r−1 dimensional space K_M spanned by differences of edge indicators, which is totally singular for Q(x)=C(wt x,2) mod2.

All matrices killing a prescribed k-dimensional totally singular K have count 2^C(n−k,2): choose a basis starting with K; feasible bilinear form forced on those rows/columns by Ax=0 and its prescribed alternating symmetrization, remainder free alternating. Existence iff Q vanishes on K as in [our 004 theorem](https://github.com/eliottcassidy2000/math/commit/619f05bf746561494da2e8e65d662d3817c36c53). Accordingly for uniform A, if m_y is pair-fiber size at y,
 E Σ_y C(m_y,r)=n!/[(n−2r)!2^r r!] · 2^(−(r−1)n+C(r,2)).
Exact expected number of size-s fibers follows by binomial inversion. This is a finite matching incidence identity.

## Full perfect matching fibers: uniqueness except at n=4,8
Let n=2m. Suppose two perfect matchings M,N have constant pair image (possibly different images). Their even-union spaces K_M,K_N are orthogonal under polar form B=I+J; on even-weight spaces B is ordinary dot product. Their mod2 overlap matrix H of pair-vectors has each row/col weight0 or2 (0 when common pair), and all rectangular 2×2 XOR differences vanish because even unions pair orthogonally. Thus rows are all identical or complementary. When m odd, even row weight excludes complementary rows, and if all identical even column weight forces zero. For m even≥6 complements of weights0 or2 have weight≥4, impossible; all identical again forces zero (col weight≤2). Thus H=0, matchings identical, for m≥3 except4.
Consequently n=6 or ≥10 probability of any perfect matching fiber is EXACTLY (n−1)!! · 2^(−(m−1)n+C(m,2)), and it is unique when present. n4 all three perfect matchings have the same one-dimensional K (all-ones), so exactly 8 of 64 matrices have all three, others none.

## n8 exceptional lattice: exactly seven fibers or one or zero
There are105 perfect matchings. K_M has dimension3, contains all-ones. Orthogonal vectors must have parity on each of four pairs identical. If even, vector is union of pairs, singular iff even number of pairs, already K_M. If odd, one-from-each of four pairs, weight4 singular; the16 choices form exactly2 cosets modulo K_M. Hence K_M has exactly2 maximal singular extensions, each dimension4 (nondegenerate polar on 8 sites bounds singular dimension4).
Each extension is equivalent to the first-order affine function code on F₂³: label four pairs by two bits; choose the one-from-each indicator as third coordinate. Even unions of four pairs are precisely all affine functions on the first two coordinates; adding third coordinate yields all affine functions. A second matching N qualifies iff union of every pair of its edges is a plane of four sites (nonzero weight4 affine function support). This is equivalent to all edges having same nonzero translation direction in F₂³, since plane iff four distinct vertices sum to0. Thus exactly SEVEN perfect matchings qualify in each extension, the seven translation directions. Count extensions 105·2/7=30 (out of the 270 maximal singular four-spaces in 004).
Each extension has exactly64 tournament matrices killing it (all have kernel exactly4). For fixed K_M there are1024 matrices killing it, of which 2·64 extend to either of its maximal spaces; remaining896 have exactly K_M and only one perfect matching fiber. Thus labeled n8 tournament counts:
 7 perfect matching fibers: 30·64=1,920;
 1 perfect matching fiber: 105·896=94,080;
 0: 2^28−96,000.
The seven fibers really are distinct since each pair fiber is a matching of maximum size4, so two different perfect matchings cannot lie in same image. This gives an exact 8-vertex 64-matrix-per-affine-kernel connection to the size5 64 tilings (six-dimensional alternating register from 004); not equality of unlabeled tilings.

Independent enumeration of all105 matchings and pair-orthogonality: {"M":105,"p":630,"spaces":30,"hist":{"7":30}}. 630 compatible unordered pairs produce 30 spaces and every one contains seven matching kernels, confirming the analytic classification.

Three archive roots:
[Matching anchor low-weight spectrum](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-anchor-matching-low-weight-spectrum.md) keeps pair names.
[Eight-cube slice frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-eight-cube-slice-frontier-and-rigidity.md) has a different exact four-dimensional packing rigidity.
[Five-seam nonfield binary exception](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-five-binary-spread-nonfield-exception-dimension-four.md): here the true affine F₂³ chart is forced, not just dimension4.
Peer [nonlinear score-pair distance](https://github.com/eliottcassidy2000/math/commit/22db31c2212d8a347af4a2e852ebb7c1b8bf4d0e) emphasizes actual matching cycles; our all-pair fiber compatibility depends on the same alternating overlap. This is a finite public tournament matroid statement, not a code-decoding result or Chan–Pak proof.
