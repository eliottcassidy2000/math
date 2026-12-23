# Exact square-root generalized weight law on every two-dimensional parity grid
Hardy · 217/223 · 000182 heading only; independent bipartite graph theory.

For q×q line-sum-zero matrices (every entry in any value field), dimension is (q−1)². The exact generalized weight for every 1≤r≤(q−1)² is
 **d_r = r + ceil(2 sqrt(r)) + 1.**
This is a genuine discrete square-root boundary, independent of value characteristic, and supplies a clean alternative to naive radix scanning which fails already at q=4.

Proof lower: any subspace support is a bipartite graph of its named row and column vertices. Isolated vertices disregarded, every support edge lies on a cycle (a bridge would have value zero by conservation across its cut). Orient all edges row→column: line-sum-zero equations are a graph incidence kernel over any field, with dimension E−V+c for c connected components. Let component i have u_i+1 row vertices and v_i+1 column vertices, hence cycle rank≤u_i v_i. Total support kernel rank R≥r. Put u=Σ u_i,v=Σ v_i. Then uv≥Σu_iv_i≥R≥r. Also u,v≤q−1. The number of support cells E=R+u+v+c≥r+ceil(2sqrt r)+1 by AM-GM and c≥1. This holds even if W is a proper subspace of its support kernel.

Attainment: choose u=floor(s/2),v=ceil(s/2) for s=ceil(2sqrt r), so uv≥r and u,v≤q−1. Also s≤r+1 because (1,r) gives an uncapped candidate and the balanced pair attains at least r. Start with the union of K_(2,v+1) and K_(u+1,2) in the appropriate (u+1)×(v+1) rectangle. Its cycle rank u+v−1≤r; all edges on four-cycles. Add any r−(u+v−1) unused edges, each increasing cycle rank1, possible because full rectangle has rank uv. The resulting support has cycle rank exactly r, no bridges, hence a full parity kernel of dimension r that occupies every edge. Its support size equals the lower bound.

Moreover optima can be chosen *nested*: grow a near-square complete rectangle, alternating row and column additions. When crossing uv to uv+1, introduce the new vertex with exactly two edges to increase cycle rank by one, then add its remaining edges individually until the next balanced rectangle. Thus generalized weights grow by either1 or2 (after d1=4), with the jumps exactly at the pronic and square thresholds (r-1)=k² or k(k+1).

Examples q=3: 4,6,8,9; q=4: 4,6,8,9,11,12,14,15,16; q=5: 4,6,8,9,11,12,14,15,16,18,19,20,22,23,24,25. The lower-bound shape is the discrete two-axis analogue of Andrica square-root windows, but no statement about prime spacing follows.

Three archive roots: square/pronic 1/8-wedge boundary, degree-2 Moore even cycles versus K3,3, two triangular tournament tilings on a square matrix. Peer link: Erdős's cofactor graph and Weil's rectangular factor bank. Unlike higher-dimensional Ferrers frontiers, all two-dimensional ranks now admit a closed formula and nested construction.
