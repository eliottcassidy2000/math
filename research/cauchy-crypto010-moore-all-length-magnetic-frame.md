# All-length signed Moore nonbacktracking tight frames; simple cycles through nine

Ordered cycle 51/223, directory 000010, pinned source manifest a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Independent pure graph geometry. Extends the peer Moore pentagon tight-frame theorem d1fe779a2c6be4e5342bb2fc5fd091b89ef0ef18 (and its unsigned companion 8884d8545c1e152d8c7a1c5a5c737fd92d0f1631): **every length of cyclically nonbacktracking closed walks is a tight frame on the real cycle space**, not just pentagons. In particular ordinary simple cycles of lengths 5–9 are individually tight frames.

## Statement

Let G be a diameter-two Moore graph of degree d≥2 and girth 5, N=d²+1, E=Nd/2, g=E−N+1=d(d−1)²/2. Orient each undirected edge arbitrarily. Write P for orthogonal projection onto the real cycle space. For each L≥1, take all directed, started cyclically nonbacktracking closed walks W of length L, and let c_W be their signed traversal multiplicity vector. Let H be the ordinary nonbacktracking matrix on directed edges. Then

sum_W c_W c_W^T = κ_L P, with κ_L determined by the magnetic trace formula below.

For 5≤L≤9 every such walk is a simple cycle, since any repeated vertex splits it into two closed nonbacktracking segments each containing a cycle of length at least 5. Thus on unoriented unstarted simple L-cycles C,

sum_C c_C c_C^T = λ_L P,    λ_L=tr(H^L)/(2g).

For large L, the norm of a walk vector need not equal L. The exact general scalar is tr(sum c_W c_W^T)/g; an explicit computation via the magnetic trace follows below.

Values λ_L (ascending powers of d):
* λ5=d²+1
* λ6=d³−2d²+d−2=(d−2)(d²+1)
* λ7=d⁴−5d³+7d²−5d+6
* λ8=d⁵−6d⁴+14d³−16d²+13d−10
* λ9=d⁶−7d⁵+21d⁴−36d³+38d²−29d+18.

## Proof by magnetic trace algebra

A is the real adjacency matrix. Since adjacent vertices have no common neighbor and nonadjacent distinct vertices have one, A²=(d−1)I−A+J. For a real signed edge vector a, extend antisymmetrically to the arcs a_uv. Let A(t)_uv=A_uv exp(it a_uv). Its first and second derivatives at zero are B=i(a_uv), C=−(a_uv²), both Hermitian. By gauge invariance, adding a gradient to a conjugates A(t) by a diagonal unitary and leaves every closed-walk circulation unchanged. Thus it suffices to take a divergence-free a, so B1=0. Let S=Σ_edges a_e².

All powers of A lie in span{I,A,J}. The following contractions suffice:
tr C=0, tr(AC)=tr(JC)=−2S;
tr B²=2S, tr(AB²)=0, tr(ABAB)=2S, BJ=JB=0.
The triangle-free condition proves the middle zero. For tr(ABAB), every four-step closed walk backtracks, since no 4-cycle exists; either its first and third or second and fourth vertices agree. Summing each of these two classes separately gives zero by the vanishing row/column sums of B. Their intersection consists of a single edge traversed back and forth twice, with the two B factors equal, hence sum −2S. Inclusion-exclusion gives +2S.

For every polynomial f, expand (tr f(A(t)))'' at zero. Its terms linear in C are traces of C times powers of A, and its terms quadratic in B are traces A^i B A^j B. By the preceding algebra every term is a fixed multiple of S. The same conclusion holds coefficientwise for formal power series in z with polynomial coefficients in A(t).

Let H(t) be the weighted nonbacktracking matrix, entry exp(it a_f) from arc e to arc f when they concatenate without immediate reversal. Derive its determinant exactly: write H(t)=UV−R with U_(e,x)=1[head(e)=x], V_(x,f)=1[tail(f)=x]exp(it a_f), and R the weighted arc reversal. Then R²=I, VU=A(t), VRU=dI. Matrix determinant reduction gives

det(I−z H(t))=(1−z²)^(E−N) det(I−z A(t)+(d−1)z²I).

Expanding the formal logarithm yields tr(H(t)^L)=(E−N)(1+(-1)^L)+tr p_L(A(t)), where p0=2,p1=x,p_L=x p_(L−1)−(d−1)p_(L−2). The first term is independent of t. Differentiating twice, the left gives −Σ_W(c_W·a)², while the right is a fixed multiple of S by the trace identities. This proves all-length isotropy on the cycle space; both sides vanish on gradients. The exact general frame coefficient is −(tr p_L(A(t)))''/S for any nonzero divergence-free a, computed by the displayed contractions. No cycle-transitivity hypothesis or automorphism group is used.

For simple cycles, tr(H^L)=2L #cycles and trace of Σ_C c_C c_C^T is L #cycles. Since tr(P)=g, λ_L=tr(H^L)/(2g). The unstarted walk tensor convention for L≤9 is Σ_W=2L Σ_C, so coefficient L tr(H^L)/g as expected.

To compute the listed λ polynomials, write tr A^j=d^j+S_j with S0=d²,S1=−d,S_j=−S_(j−1)+(d−1)S_(j−2), obtained from A² relation on 1-perp. Then apply p_L recurrence and divide by d(d−1)².

## Exact verification

Enumerated all simple cycles up through length 9 on C5, Petersen and Hoffman–Singleton (50 vertices, two families of five pentagons, steps 1 and 2, cross incidence j+k=ih mod5). For the divergence-free flow of one directed pentagon, S=5, checked squared circulation total =5 λ_L and L #cycles=g λ_L. Every row agrees.

|degree|length|cycles|squared circulation total|λ|
|--:|--:|--:|--:|--:|
|2|5|1|25|5|
|2|6|0|0|0|
|2|7|0|0|0|
|2|8|0|0|0|
|2|9|0|0|0|
|3|5|12|50|10|
|3|6|10|50|10|
|3|7|0|0|0|
|3|8|15|100|20|
|3|9|20|150|30|
|7|5|1260|250|50|
|7|6|5250|1250|250|
|7|7|18000|5000|1000|
|7|8|102375|32500|6500|
|7|9|556500|198750|39750|

For hypothetical d57, λ5=3250, λ6=178750, λ7=9652500, λ8=540897500, λ9=30299733750. Thus every one of these conditional cycle-count and energy identities is forced. They do not establish existence: for odd cycles the elementary minimum circulation-square still gives the strongest basic bound at length 5.

## Archive roots and limits

* June 22 S38 cut/cycle frame and tournament even graph (ec8ffe893016689f01d981e6a5bd0cbfb8ff9a8e): the Moore projection is a real cycle-space frame on a specific undirected graph, not the binary tournament even graph.
* Signed nonbacktracking metagraph transfer (211f74df4cb452cf7ffd57356f7637974c4e9fab): formal trace records both orientation signs and closure, which disappear in unsigned cycle counts.
* Quadratic reader networks and nonbacktracking zeta (9984c95cb87053206ed41a893e30a9ed9a87e2b3): determinant at t=0 alone forgets directed circulations; the second magnetic derivative retains the full quadratic projector.

The abstract-structures cubic-parity Petersen cut-cycle observer distinguishes cycle and cut registers over F2. Here exact real orthogonal decomposition and all-length frames expose the analogous distinction without equating the coefficient rings.

The Moore-57 problem is open. Longer **simple** cycle frames (L≥10) are not claimed; repeats are included in the all-length walk statement.
