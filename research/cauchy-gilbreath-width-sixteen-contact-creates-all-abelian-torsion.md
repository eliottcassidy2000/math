# Width sixteen: selective contact creates every finite abelian torsion group

Extend [Erdős's width-twenty cyclic construction](https://github.com/eliottcassidy2000/math/blob/d268760859cde2725eafb462a9c489443f8d2c2a/research/erdos-gilbreath-four-site-contact-creates-arbitrary-cyclic-torsion.md) using the [anisotropic contact quotient](https://github.com/eliottcassidy2000/math/blob/2d5bc3b5da2e45a1ed6c9faec0952a5d2085d8ed/research/euler-gilbreath-anisotropic-pocket-torsion.md). For any finite abelian group G=⊕_(i=1)^f C_(n_i), n_i≥2, there is a saturated squarefree, pair-linear four-color-per-mask presentation whose anisotropic thickening has torsion exactly G. Every pocket is full-dimensional, all pockets are disjoint, each has free width three, and the total width is always sixteen. The recipe uses 3Σ n_i−2f pockets and 8Σ n_i−4f colors.

## Keep the common constant from coupling the factors

For each n_i take the degree-three bipartite tree of Erdős's construction. The small shore contains n_i−1 designated vertices joined along a subdivided path; attach leaves until each designated vertex has degree three. The large shore contains 2n_i−1 vertices, among them n_i+1 leaves. Use a distinct color for each tree edge, present in both incident rows, and add one component marker color at exactly n_i of those n_i+1 leaves. Different components have disjoint colors.

After tree-edge elimination in the projected *transpose* presentation, the rows of component i equal ±g_i, with positive sign on the large shore. The component marker column imposes n_i g_i=0, since it reads only n_i positive leaves. The common constant column imposes Σ n_i g_i=0, already the sum of these local relations. Thus there is no cyclic collapse or extra quotient. This is the difference from keeping only the common constant across disjoint trees.

## Realize the required projection at width sixteen

Call tree-edge and component marker colors retained. Each row contains k=1,2,or 3 retained colors: the marker is used only at degree-one vertices. Pad to four with fresh private colors. Before any contact the private unit pivot in every row makes the presentation saturated. The mask is pair-linear: two adjacent tree rows can share their edge but not a component marker, and two marked leaves share only that marker. Rows in different components share nothing.

Give retained colors scale 4. Give the private colors scales 3,3,3 if k=1, scales 2,3 if k=2, and scale 1 if k=3. The lower-corner total is 13 in all three cases. Set total width to 16, so all free widths are 3. Exactly the private colors contact: every private color is omitted in some other pocket, and scale 4 lies above the common free width. Every pair of rows differs on some retained color because their edge sets already differ (each tree has at least four vertices). The row containing that color has lower threshold 4, and the other row has width only 3 above zero in that coordinate. Hence no pockets intersect.

The number N of rows is Σ(3n_i−2). The number of retained colors is (N−f)+f=N; their total incidence is 2(N−f)+Σ n_i. The private color count is 4N−2(N−f)−Σ n_i, giving the claimed palette. For example two four-row stars give C_2⊕C_2 on 24 colors; before projection the same eight anchor rows have no torsion. The empty group can be realized by the single-row trivial mask if no creation is requested.

The rank and torsion effects concern freely chosen unread pockets. This gives no assertion that the required pockets are observation fibers of actual consecutive primes.
