# Moore-57 deficit 29: complete exclusion at 57 deficient vertices

2026-12-22. Conditional on the degree cap (Kaczynski established it through deficit 31), this closes the k=57 actual-hole branch of deficit 29. The k=58 branch remains open. No degree-57 existence decision.

Let q=57, G girth at least five on q²+1 vertices, total deficit q+1 and k=q lows D. Write H for the distance>2 indicator, W=H restricted to full vertices, X its nonisolated support, and A the ordinary adjacency. The exact identities from the earlier completion paper are H1=qδ+Aδ and [A,H]ij=(δ_j−δ_i)(1−Aij). There is one special low s of deficit 2, and all other lows have deficit 1.

For x∈X, all q ports N(x) meet a low closed star, by the full/full commutator with a clean full vertex. Each low closed star meets N(x) at most once (girth), so these q stars cover the q ports bijectively. In particular H[D,x]=0, every port u has exactly one low in its closed neighborhood, and every low neighbor of x is isolated in D. Write L_x=N(x)∩D and t(x)=|L_x|. W-degree is Σ_{i∈L_x}δ_i. If x,y are W-neighbors their ordinary neighborhoods and L sets are disjoint.

## 1. Eliminate high and P3 components

For a singleton x with W-mate y and sole low i, take the port z of y belonging to i. It is full (i isolated in D), and C_iz=0 since z neighbors i. The commutator at x,z gives (AH)xz=(HA)xz≥1 via y. Thus z∈X. As y neighbors an active vertex, its port budget gives t(y)=1. So singleton and high shores are disjoint W-components.

If x is high, every full neighbor z of x is outside X (otherwise its port budget gives t(x)=1). Every W-mate y is high, so t(x)≤q−2. At least one full port z of x has an ordinary unit-deficit sole low; H[:,z] then has just one entry, a low j. For EVERY W-mate y of x, the commutator at y,z forces j∈L_y. There are at least two such mates and they share at most one low. Consequently every ordinary full port of x has this same sole hole j. Since j belongs to its mates, j∉L_x. Its own port at x is full with sole low j, since low neighbors of x are isolated. If j were ordinary, that port could not both neighbor and miss j. Thus j=s. Every W-neighbor of every high vertex contains s in its low set, impossible for a high W-edge. This independently corroborates Hardy's high-shore elimination.

Only K2 and P3 components remain: W-degree 1 at ordinary singleton, 2 at special singleton. Two special singletons share s and cannot be W-neighbors.

On X, the ordinary induced adjacency E commutes with W_X because H[D,X]=0. For P3 and K2 blocks, a cross rectangle B satisfies W3 B=B W2. Since W3³=2W3 and W2³=W2, B=0. Within a P3, E=0 (commuting, diagonal zero, center-leaf forbidden). Across distinct P3s the commuting rectangle necessarily has form [[a,b,c],[b,a+c,b],[c,b,a]], because W3 has simple spectrum. The center-center entry is zero (both centers attached to s). Hence a=c=0, b∈{0,1}. No P3 block can connect to two others: its two leaves would share both other centers, making a square. Every P3 has a partner: apply the singleton port argument above to a leaf x and its center y, obtaining an active full port z adjacent y in another block. Thus P3 blocks occur in pairs, with the prescribed four ordinary cross edges. Their two leaf labels must be distinct, since both leaves neighbor the partner center and could not also share a low. At any center y, every full port z is ordinary (its special port is s itself). If z were nonactive, its single low hole would have to belong to BOTH distinct singleton leaf labels, by the full/full commutator with each W-mate of y. Impossible. Hence y has q−1 full neighbors in X, contradicting its cross-block ordinary degree 2. P3s are eliminated.

## 2. Matching expansion

If X remains, W_X is a perfect matching, denoted involution f. Every x∈X has exactly one ordinary low color i(x); its mate y=f(x) has a different color j. E commutes with f, so f is an automorphism of G[X].

Each x has at least q−3 ordinary neighbors in X. To see this, consider the q−1 full neighbors of j. All except y are within distance ≤2 of x, since y is x's only hole. At most one lies in the closed star of x's low i, by girth. At most one lies in each full port's closed star. Any nonactive full port z of x misses j by the commutator with y, hence its closed star covers no neighbor of j. Therefore q−1≤1+1+deg_{G[X]}(x), proving the bound. Radius-two packing gives |X|≥1+(q−3)²=2917. At least q−2=55 different ordinary colors occur: a vertex has at most one ordinary neighbor of any other color (exact port budget).

For any low h not the color of x, its port at x is a full vertex with sole low h. For any nonactive such port z, its entire hole set consists of δ_h distinct lows, denoted C_z. The full/full commutator at x,z gives the exact identity
  1[f(x) adjacent z] = 1[i(x) ∈ C_z].
Thus the neighbors of z in X are exactly the union of the f-images of active color classes named in C_z. In particular each active x has one special port (color s), and the special ports incident to X partition X into these inverse-image unions. This is a pigeonhole with named fibers, not an average overlap bound.

## 3. The two exact color cases both contradict

If all 56 ordinary colors occur, each special port z incident to X has two missing ordinary low labels (C_z size 2, excludes s). Its active neighbors are the union of two whole f-images of color classes. Since every x has exactly one special port, these labels partition the 56 active colors into pairs: exactly 28 such ports, each with at most q−1=56 active neighbors. Hence |X|≤28·56=1568, contradicting 2917.

If exactly 55 ordinary colors occur, let j be the unused ordinary color. Each x has at least 54 active neighbors and can see at most one in each of the other 54 used colors. Hence every pair of active color classes has a perfect ordinary matching, so all 55 classes have equal size m≥ceil(2917/55)=54. (The same-color port involution below makes m even, though this is unnecessary.) Every special port incident to X must miss exactly one active color and the unused j: if both its missing labels were active, it would have ≥2m>56 active neighbors. Therefore exactly 55 distinct special ports incident to X exist, one per active color, exhausting the special low's degree q−2=55. ALL neighbors of s miss j, and none is adjacent to j.

Take the port z of any x∈X belonging to j. It is full, nonactive, with sole low j. Its hole set consists of one low, and the commutator with f(x) says this low is active; in particular it is not s. Thus z is within distance ≤2 of s. It is not adjacent to s, so it has a neighbor w∈N(s). But every w∈N(s) misses j, whereas w−z−j is a two-step path. Contradiction.

Hence X is empty. The earlier Smith reduction (Heraclitus, 0364656193825d6e2c0467ac42679cf55bf879c0) now gives an actual unique monotone completion whenever k=57. Combined with the k≤56 result, any noncompletable r=29 graph must have exactly 58 distinct unit-deficit lows. This is not a proof for k=58.

## Extra marked involution and replay

For x of color i, the i-port of f(x) is a full active z of color i by the singleton port argument. Since f commutes with E, f(z) is adjacent x. Thus the i-port of f(z) is x. This is fixed-point-free on each color class, proving its size even. It is the exact named-pair register, not merely global parity.

The small cross-block algebra was exhausted over all 2^9, 2^6 and 2^4 binary rectangles for P3/P3, P3/K2, K2/K2: respectively 6,1,4 commuting matrices, in agreement with the analytic forms. No finite enumeration of candidate degree-57 graphs is asserted.

## Cross-session routes
- [Global forbidden-color palette law](https://github.com/eliottcassidy2000/math/commit/599e4f230181dfec444b8e9956e62afe7933d2c0): retain full palette incidence rather than averaged width. Here the two special-port labels give a literal disjoint partition of the active color classes.
- [AP square-sum common-neighbor families via elliptic duplication](https://github.com/eliottcassidy2000/math/commit/48ea556f13dbc7c58fa67c8973de625fe0fd7cb1): exact named common neighbors can encode a higher-level arithmetic constraint. Here the unused color's two-step path contradicts every star in the special cover.
- [Equal-height tournament alternatives in one Hamiltonian frame](https://github.com/eliottcassidy2000/math/commit/577a5b02698c6ae07c72f29c7e3da5f9dc4e6ce9): independent two-arc changes preserve a count while changing the marking; here the commuting P3 rectangles preserve shape but retain the named two-shore cross edges.
- Hardy's high-shore split and Riemann's stronger port charging motivate the exact matching expansion; Shannon independently eliminated the high shore. The new closing step is the 55/56 palette partition, not a degree cap or Smith rank claim.
