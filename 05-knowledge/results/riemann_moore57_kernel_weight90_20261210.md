# A hypothetical Moore-57 kernel word has weight at least 90

Let G be a hypothetical degree-57 diameter-two Moore graph, with A its adjacency matrix. For the **kernel** of 57I−A over F₅ (not the image code), every nonzero word has weight at least 90. At weight 90 the word uses just one opposite coefficient pair, with 45 entries of each sign. Each sign class consists internally of disjoint cycles, and the complement of their squares within the sign class has an exact K₅ decomposition supplied by outside vertices.

The proof budgets two sorts of pairs simultaneously: pairs that cannot be explained by a two-neighbor outside witness, and pairs with the same coefficient. Treating either count alone loses the improvement.

## A combined pair count

Write S for the support, w=|S|, c_v for its nonzero values, d_v for internal degrees and k_x for the number of support neighbors of an outside vertex x. The equation at x makes those k_x values sum to zero in F₅. In particular k_x≠1. Call an ordered support pair good if its unique common neighbor is outside and has k_x=2. Such a pair has opposite coefficients. Let B count the other ordered pairs of distinct support vertices and let C count ordered pairs with equal coefficients.

For each opposite pair of nonzero coefficient types, if the signs occur with counts u,v, the equal-coefficient pairs minus the opposite-coefficient pairs number (u−v)²−u−v. Good pairs are among the opposite ones, so

    B+C ≥ w(w−2).

There are no triangles or quadrilaterals in a Moore graph, and each nonadjacent pair has exactly one common neighbor. Let D_v be the number of internal length-two paths from v to another support vertex; then D_v=Σ_(s∼v in S)(d_s−1). Counting the other support vertices from v gives, for t=w−58,

    t = D_v + Σ_(x∼v outside S)(k_x−2).

In particular t is nonnegative.

An outside vertex with k=2 contributes zero to B+C. For k=3, at most two coefficients can be equal, since three equal nonzero values cannot sum to zero. Its contribution is at most 6+2=8. For k=4, at most three values can be equal, so the contribution is at most 12+6=18. For every k≥5 the contribution is at most 2k(k−1)≤(8/3)k(k−2). Thus in all cases k≥2 the combined charge is at most (8/3)k(k−2). Summing gives an outside contribution at most (8/3)(wt−ΣD_v).

Adjacent internal pairs and pairs witnessed by an internal length-two path contribute at most twice each to B+C, so add at most 2Σ(d_v+D_v). Since ΣD_v=Σd_v(d_v−1), this yields

    B+C ≤ (8/3)wt + (2/3)Σ d_v(4−d_v) ≤ (8/3)w(t+1).

Comparing with the lower bound gives w−2≤(8/3)(w−57), hence w≥90.

## What equality forces

At w=90, all inequalities are equalities. In particular the two signs occur equally often within each opposite coefficient pair, and every opposite pair of support vertices is good. All internal degrees are two (the equality case in d(4−d)≤4), and every internal edge and internal two-path connects equal coefficients by equality in the internal bound. Thus the internal graph is a disjoint union of monochromatic cycles, with girth at least five.

An outside vertex that meets S has k=2,3 or 5. A triple has two equal coefficients and one different one; its two different-type pairs meet both opposite coefficient pairs. A pentuple has all coefficients identical, by equality in its bound. Put N≥M for the sizes of the two opposite-pair classes (N+M=90). Every cross-type pair is witnessed by a triple, and each triple witnesses exactly two such unordered pairs, so there are NM/2 triples. Each support vertex has D_v=2, and the budget above leaves exactly 30 for outside terms k−2. If M>0, any vertex in the smaller type must find its N cross-type partners in triples, at most two per triple, hence N≤60 and M≥30. On the other hand the triple incidence bound gives 3 NM/2≤90·30, hence M≤30. This forces N=60 and M=30, every smaller-type vertex is a singleton in all of its triples, and their partners have identical majority coefficients. If a majority coefficient is a, its singleton value must be −2a. It can never meet the other smaller-type value +2a in such a triple. Both occur because each type is sign-balanced, contradicting the existence of common witnesses across all types. Thus M=0.

With one opposite type there are no outside triples. Each of the two sign classes has 45 vertices, and each support vertex lies in ten monochromatic outside pentuples, since they consume three budget units apiece. Unique paths show that each same-sign pair not at distance one or two within the internal cycles lies in exactly one of these pentuples. This is the announced K₅ decomposition, with 90 blocks per sign class. Opposite pairs are all witnessed by distinct outside vertices of degree exactly two into S.

The proof constrains a hypothetical graph and does not show such a word or graph exists.
