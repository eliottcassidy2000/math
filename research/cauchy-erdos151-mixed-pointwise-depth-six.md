# Erdős 151: mixed partial-pinch depth six by a localized four-path certificate

2026-12-22. In the established simple triangle-free triangular-module reduction, let B be the noncubic modules, P their private corners, L=sum_(v in B) deg(v), b=|B| and E_r the edges whose endpoints are at distance at least r from B. We combine [Hardy's local square veto](https://github.com/eliottcassidy2000/math/commit/ef614fcbd8b421d1f82082e2a126e3bd2f6ffd2c), [Gauss's open-Petersen weak-capacity replay](https://github.com/eliottcassidy2000/math/commit/d3d0e471f2e1d76a52e8d32450bfbd9a8747f0ae), and the [pointwise inverse-return argument](https://github.com/eliottcassidy2000/math/commit/52e4e0a5dd22331b836d850107e88a3476246c72). Riemann has independently sharpened the square-free depth bound to two and subsequently N<=3P ([discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797964266481619)); we now focus on the mixed regime, where squares exist.

**Theorem.** Even allowing squares, E_6 is empty. Consequently

  N <= b + (125/3)L <= floor(253P/3).

This is a pointwise mixed bound, not a proof of the degree-nine or general conjecture. It uses Hardy's precise statement that no square has ALL its vertices at depth at least four, rather than the weaker observation that no square meets depth six.

## 1. Sitewise saturation at depth six

Suppose i=UV belongs to E_6. The two ends of each of the two middle seams of both forward and inverse returns lie at depth at least four, hence are cubic. Every one of the eight incident return slots is defined. All four ordinary low labels of i are distinct, since duplicates would form a square containing i. No return can hit itself or a high-face edge; the nonbacktracking four-edge path would close a triangle or square containing an endpoint of i. A square containing even a single vertex at depth six is impossible by Hardy (every vertex of a square is within distance two of that vertex). The same fact bounds each unordered low pair at i to one return: if the known low connector used one of the middle path's endpoints, this would form a triangle or square through an endpoint of i. Hence it must connect the opposite endpoints, whose two-edge middle path is unique (two distinct paths give a square containing an endpoint of i). The reversed physical path cannot also carry a return because actual and opposite matchings differ.

The only remaining receiver at i is its extra center x. For each of the four choices of endpoints of i and x there is at most one two-edge middle path, again because two distinct ones give a square through an endpoint of i. The path can carry a return in only one direction. Since four lows absorb at most four of the eight incident returns, the extra pair must carry exactly four, using every endpoint combination. In particular x is not a leaf/private terminal (only one reachable nonleaf endpoint); in fact a middle path starting at depth six cannot even reach a noncubic module.

Thus the four-path core is forced. Write x=AB. Its endpoints have depth at least four, the four distinct intermediate vertices P_UA,P_UB,P_VA,P_VB have depth at least five, and the two endpoints U,V have depth at least six. The core is the K4 subdivision with four cross edges subdivided once and opposite edges UV,AB unsubdivided. Distinctness follows from the triangle-free hypothesis and the uniqueness of each middle path; each hub is saturated at degree three.

## 2. Why no global square-free assumption is needed for the reverse attachments

No pair of intermediates is adjacent. If they share a hub, an edge gives a triangle. If they are diagonally opposite, adjacency gives a square through UV (and all its vertices are deep). Therefore each intermediate's third neighbor lies outside the eight-site core. Each such exterior vertex, attached to a depth-five intermediate, has depth at least four.

At x all four known ordinary lows are also distinct, even though x might be shallower than i. Indeed a square containing x would have to go from A and B through two distinct intermediates, and then join those intermediates by an edge. Their adjacency has just been excluded. Both A,B are cubic, so x has the full physical collar and i is its unique extra center, by symmetric physical adjacency.

Consider the route i,e,f,x with e=U P_UA, f=P_UA A. If this physical path carries the return from i to x, reverse the last marked matching: the opposite pairing from x through f selects the third edge w=P_UA R; the actual matching at w leads to y=RS. This is a valid return from x. R is outside the core; y is neither i nor a high-face neighbor of x, since every hub is saturated inside the core. The return must be an ordinary low pair at x. Its closing connector attaches an endpoint of x to an endpoint of y. It cannot attach R, since neither A nor B has any neighbor outside the core. Thus S belongs to the core (a known neighbor of A or B). In particular S has depth at least four. Now *all* vertices of this middle path and its closing connector are at depth at least four, so every alternate triangle/square is genuinely excluded by Hardy. The closing connector uses opposite endpoints and yields the pentagon exactly as in Gauss's diagonal-attachment argument. S=P_VB: the alternative P_UB would give the square U-P_UA-R-P_UB-U, entirely deep. If the original path carries the return in the reverse direction, interchange i and x in this argument; both hubs are saturated, all intermediates depth at least five, and all new exterior neighbors depth at least four. The same square contradiction excludes the non-diagonal attachment.

Apply the argument to all four paths. Opposite intermediate vertices share each of the two new exterior vertices R,S, which are distinct by the cubic degree cap. The resulting named ten-site patch is exactly Petersen minus its closing edge RS, or Petersen if that edge is present. Both R and S have depth at least four and are cubic. Gauss's separately verified open/closed weak-capacity tests eliminate both patches (no remote stub matching or global assertion that every edge lies on a pentagon is used). This contradicts sitewise saturation.

The key improvement is that potentially shallow terminal x does not need a globally square-free neighborhood. Its actual four-path subdivision forbids a square containing x, and the forced closing connector in the reciprocal step must touch a named hub. Hence every square used in the proof has the four-deep property. The possible shallower vertex at the end of an arbitrary informal return is irrelevant: when the return is a required ordinary low, its terminal is named in the core.

## 3. Mixed boundary size

E_6 empty implies every vertex has depth <=6, and layer six is independent with all neighbors in layer five. As in the square-free radius proof, n_1<=L, n_(j+1)<=2n_j for j<=4, and 3n_6<=2n_5. Therefore

  N <= b + (1+2+4+8+16+32/3)L
    = b+(125/3)L <= (253/3)P.

If a component has B empty use the established full-cubic closure. No optimality claim for this mixed constant; the next issue is exact E_5 neighborhoods and using compulsory boundary resources for a Hall selector.

## Three further archive splices

* [March OCF path-homology comparison](https://github.com/eliottcassidy2000/math/commit/953acfd18479843e7240ac60b43fca616e570440): distinguish the actual allowed path chain bank from coarse cycle invariants. We use only its named-path methodological idea, not its speculative Betti-number formulas.
* [Growing local repair radius of Kneser book hosts](https://github.com/eliottcassidy2000/math/commit/649426a111b09a040e6d2050fe5e5317c268f6d4): when a tentative insertion uses all the available edits, its named endpoint leaves an uncovered surviving edge; here the locally saturated receiver forces the entire contradictory core.
* [Marked square-sum subdivision holonomy](https://github.com/eliottcassidy2000/math/commit/c0627b5eb23fa87bf3768403f62f4e551a2bd9a1): joining paths at actual branch sites preserves exact endpoint transport rather than an abstract intersection count. The four returned paths retain the hubs and force the opposite attachments even when the region outside them contains squares.

## Addendum: exact square debt at the stronger depth-five cutoff

[Ramanujan's independently audited private-stub localization](https://github.com/eliottcassidy2000/math/commit/079191e4c1d9ca23537cdb085b8bb062106ac2b3) has now strengthened the mixed cutoff to E_5 empty and every square meeting layer at most two. It supersedes the radius-six bound above (which remains an independent localization from Hardy's weaker input). An exact boundary accounting using this improvement gives the new square-sensitive inequality

  N + S <= floor(125P/3),

where S counts all literal squares in H, not just square clusters. The following stronger exact deficit formula is inspired by [the shared BFS boundary-loss ledger](https://github.com/eliottcassidy2000/math/commit/4d9e7a3f550ef52ef2542df47ba037f6e3904a34).

Let n_j be the layer sizes, q_j the number of edges from depth j to j+1, s_j the number of edges internal to layer j, and r_j=q_(j-1)-n_j for j>=1 (repeat arrivals). Put q=q_0=L-2s_0. Every layer-j vertex j>=1 is cubic, hence

  q_j=2q_(j-1)-3r_j-2s_j.

The last layer is independent, with n_5=q_4/3 because all three incident edges run downward. Expand N=b+sum_(j=1..4)(q_(j-1)-r_j)+q_4/3. This gives the EXACT identity

  125P/3 - N
    = 62(P-b) + (122/3)s_0
      + 30r_1 + 14r_2 + 6r_3 + 2r_4
      + (58/3)s_1 + (26/3)s_2 + (10/3)s_3 + (2/3)s_4.

Here q=3b-P-2s_0, giving the first two terms. All terms are nonnegative. This identity is independent of any square count.

Charge every square to this deficit as follows. A square has layer span at most two, and its minimum layer is at most two by Ramanujan, so its maximum is at most four.

* If a square has a strict local maximum (a vertex with both square neighbors one layer closer to B), charge the square to one such vertex. At a vertex with k downward edges there can be at most 2*binom(k,2) such squares, because a pair of downward neighbors has at most two common neighbors besides this vertex. For layers 1,2,3, k<=3 and r_j counts k-1 per vertex; the displayed r_j coefficients (at least six) more than pay that bound.
* At a strict local maximum in layer four, its square must have the unique opposite vertex in layer two and the other two in layer three. A layer-two vertex has a predecessor in layer one, hence can be adjacent to at most two of the k downward neighbors of our layer-four vertex. Each such square therefore consumes two different neighbor-to-layer-two incidences, and no such incidence participates in two squares through the fixed maximum. There are at most 2k such incidences (each layer-three neighbor already uses one edge to the maximum). Thus at most k squares are charged here, <=2(k-1) for k>=2. The exact coefficient 2r_4 pays, rather than the generic looser bound.
* If a square has no strict local maximum, its cyclic layer walk has at least two horizontal edges (otherwise every step is +/-1 and some vertex is a strict maximum). Its horizontal edges are at depth <=3, since a square reaching depth four must have the unique strict maximum just described. Every horizontal edge belongs to at most four squares by cubic degree. Charging at least two edges per such square proves their total is <=2(s_0+s_1+s_2+s_3). All these coefficients are >=2 in the exact deficit identity.

Each square is counted in precisely one of the two banks (strict maximum or no strict maximum; assign any one maximum), and the banks charge disjoint terms. This proves S<=125P/3-N. It neither assumes squares are vertex-disjoint nor treats the count of square clusters as the count of literal squares. In particular all mixed components with a square are strictly below the coarse extremal depth-five volume; square-rich components pay a linear deficit. The next problem is determining whether the actual local constraints cap these losses enough to build the Hall receiver partition.
