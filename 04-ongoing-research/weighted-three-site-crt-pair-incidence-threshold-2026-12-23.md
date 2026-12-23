# Weighted three-site CRT dial gluing: exact matching threshold by pair incidence

Each prime-positive shore has at most three sites, and all valuations are squarefree (or have higher levels of size at most two). A bank of physical pair tests must connect every shore. Costs of different physical tests may be arbitrary positive integers; a shared pair is paid only once. Equal shores are deduplicated. All pairs forced by size-two shores are bought, and all pairs outside relevant shores are discarded.

## Weighted matching theorem

Assume each physical pair belongs to at most two distinct size-three shores. Take the complete relevant bank, total cost C. An omitted pair (not forced by a two-site shore) consumes the right to omit one pair in every size-three shore containing it. A triangle remains connected iff at most one of its three pairs is omitted.

Construct a multigraph on the triangle shores. A pair belonging to two triangles becomes an edge between them with weight equal to its test cost. A pair belonging to one triangle becomes an edge to a private dummy vertex, same weight. Forced pairs cannot be omitted, so do not add them to this omission graph. Distinct physical pairs retain separate edge marks even if their endpoints agree. Exactly the feasible omission sets are matchings of this multigraph: no triangle can have two omissions. Hence the optimal total bank cost equals C−maximum-weight-matching-value. The matching produces the actual named pairs, not merely a number. All higher-level size-two restrictions are absorbed into the forced set. This works even if a single dial belongs to arbitrarily many primes, provided each physical pair belongs to at most two of the triangles.

## Weighted extension to at most three prime memberships per dial

If each site belongs to at most three distinct triangle shores, a pair uv with incidence three exhausts all triangle memberships of u and v. Its three pages are {u,v,w_i}, and the six other pairs u w_i,v w_i belong to no other triangle. So this entire book is an isolated component in the omission graph (even if the w_i occur in other triangles sharing no pair). Its optimum saving is
max{cost(uv) if omittable, Σ_i max(cost(u w_i),cost(v w_i),0 over omittable pairs)}.
After accounting for these disjoint books, apply the general matching formula to the rest. Weighted costs matter: omitting an expensive triple-shared pair need not be dominated by three cheaper private omissions, unlike the unit-cost setting. Thus polynomial tractability at dial-membership three holds for arbitrary costs and higher-level forced pairs, not just uniform counts.

## Pair-incidence three is already hard

The peer vertex-cover reduction can be restricted to maximum-degree-three graphs H. For each edge uv, create triangles {r,u,v}, {u,v,d_uv^1}, {u,v,d_uv^2} with private dummies. The pair uv occurs exactly three times; each pair r-u occurs at most deg_H(u)≤3; every dummy spoke occurs once. Hence all pair incidences are ≤3, though individual dial memberships can be higher.

Under unit costs every optimum includes uv: if it were omitted then both dummy triangles require all four spokes, and inserting uv permits dropping one spoke in each dummy, saving one. Once uv is bought, one spoke per dummy is necessary and sufficient, and the root triangle needs r-u or r-v. This is exactly 3|E(H)|+τ(H). For completeness, vertex cover hardness on subcubic H follows from the familiar 3SAT independent-set reduction: for a variable with t occurrences, make a 2t-cycle (an edge for t=1); for each clause make a triangle. Link every clause literal vertex to its own occurrence's cycle vertex representing its being false. Maximum independent set target Σt+#clauses forces an alternating half of each variable cycle and one compatible literal per clause; such an independent set exists iff the formula is satisfiable. Each vertex degree is at most three. Thus pair-incidence two versus three is a sharp polynomial/NP-hard threshold, independently of the separate dial-membership threshold.

## Verification and archive links

400 randomly generated three-site shore systems with 4–6 dials, up to 6 triangles, pair incidence at most 2, and independent test costs 1–9: explicit enumeration of all omission masks and a matching-subset DP gave identical weighted optima in every case.

The earlier degree-two Moore/odd-cycle versus three-dimensional transition is reflected here in a literal incidence threshold, not a statement about Fermat primes. The Petersen matching clock gives an actual optimizer of the shared pairs; the prior p²qr divisor-board grouping explains why incidences among the same physical columns, not just scalar determinants, survive gluing; the 64-tiling named seam and Hamming one-erasure pair conflicts now become an explicit matching or vertex-cover resource. This is a finite arithmetic graph reconstruction theorem, not a proof of absolute shtuka.
