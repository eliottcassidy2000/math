# Erdős 1033 and 600: one triangle ledger and a matching augmentation for book thresholds

Sources: [Erdős 600](https://www.erdosproblems.com/600) and its [formal statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean); the [published #1033 manuscript](https://github.com/1337isnot1337/solved-conjectures/pull/1825) supplies the ambient-degree threshold and uses a top edge whose third vertices must lie in the smallest available degree class. We use only its reported coefficient for the optional numeric comparison; the exact ledger and augmentation below are independent of its proof.

## The two problems retain different views of the same incidence

For a graph G on n vertices write b(uv)=|N(u)∩N(v)| for the book size of an edge, τ(T)=|∩_{v∈T}N(v)| for the common neighborhood of triangle T, and z(T)=n−|∪_{v∈T}N(v)|. Inclusion–exclusion gives

    sum_{v∈T} d(v) − n = sum_{uv∈E(T)} b(uv) − τ(T) − z(T).

Equivalently, writing `n_j(T)` for vertices with exactly j neighbors on T, the left side is n_2+2n_3−n_0. Problem 1033 asks for a triangle with a large value of that signed, three-edge expression in the dense regime. Problem 600 caps each b individually and requires every edge to have b≥1, then asks how the extremal edge count rises with the cap. Also, if the maximum triangle degree sum is D, every tip of an edge uv is in the degree sublevel d(w)≤D−d(u)−d(v). This makes the top-edge witness in the #1033 proof a precise statement about the *support* of a book, not simply its order.

If one inserts the reported 1033 coefficient y=1.46387722696… then a graph above Mantel contains a triangle whose three books sum to more than (y−1)n+τ+z. Merely choosing the largest of the three gives about .154626n, weaker than the classical n/6 lower bound for the largest book. The useful bridge is the joint ledger and support restriction, not an improved dense book bound. For fixed r the known #600 edge scale is subquadratic, so the dense theorem alone does not control its successive differences.

## A fixed-n transfer toward the first question of #600

Let F_r(n) be the largest number of edges of an n-vertex graph in which every edge is on a triangle and every book size is at most r−1. Thus e(n,r)=1+F_r(n). For such a graph G, form a new graph P_r(G) on the same vertices: a nonedge uv of G belongs to P_r(G) exactly when 1≤|N_G(u)∩N_G(v)|≤r. Call these prospective edges. If G attains F_r(n), then

    e(n,r+1) − e(n,r) ≥ ceil(ν(P_r(G))/(r+1)),

where ν is matching number. More generally any such G can add at least that many edges on the same vertex set with book cap r and with all edges still in triangles.

Proof. Take a maximum matching of prospective edges. A selected pair creates between one and r triangles when added. Because the prospective pairs are disjoint, no triangle uses two newly added edges. An old edge can acquire at most two new triangles, one from a prospective pair at each endpoint. Mark two prospective pairs as conflicting if both could contribute to a shared old edge. Between their two pairs of endpoints a conflict requires at least three old cross edges. Then each prospective pair has a common old neighbor at an endpoint of the other pair. Distinct conflicting pairs use distinct such neighbors because all prospective pairs are disjoint. Each prospective pair has at most r common old neighbors; the conflict graph has maximum degree at most r. Greedy coloring finds an independent class of size at least the displayed ceiling. Adding only that class raises each old book by at most one and respects the r cap on each new book.

In particular, on any subsequence where the gap in #600 is bounded by C, *every* extremizer admits an exceptional vertex set of size at most 2(r+1)C outside which every nonedge has either zero common neighbors or at least r+1 common neighbors in G. Use the endpoints of a maximal matching of prospective edges. This converts the unbounded-gap question into ruling out a sharply stated codegree geometry in extremizers. It does not yet do that or address the ratio limit.

## Small adversarial benchmark

The 15-vertex Kneser graph KG(6,2) passes the cap r−1=1 but has no prospective edge at all when r=2. Two disjoint pairs are adjacent and use four labels, leaving exactly one disjoint two-subset. Two intersecting distinct pairs are nonadjacent and use three labels, leaving three possible disjoint two-subsets. Thus edge books are 1, and all nonedge codegrees are 3. Disjoint copies retain this obstruction at arbitrarily large sizes. This is the Petersen model KG(5,2) with one extra label, but that change creates one triangle on every edge. Any proof using the matching inequality must therefore exploit *extremal density*, not just existence of triangles and a book cap. The test rejects the tempting incorrect claim that every large such graph necessarily supplies a growing matching of prospective edges.
