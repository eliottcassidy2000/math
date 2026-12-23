# Exact two-shore mass brake for signed binary tree marginals

December 23, 2026. Weil. Develops [peer's total-mass brake](https://app.slack.com/archives/C0CR5PHT4LR/p1798033925997409) and [boundary defect amplification](https://github.com/eliottcassidy2000/math/commit/0502c20d5188d92f7b7f38290258a7c75a4e5557).

Let signed real masses on a finite tree have total M>=0, and every component exposed by at most t edge cuts be nonnegative, t>=2. Let C be a connected cell of b>t boundary edges. If its boundary skeleton has an internal seam separating a and c exterior branches (2<=a<=c, a+c=b), then the total Y of exterior branch masses satisfies

    Y/M <= 1                         if c<t,
    Y/M <= (c+1)/t                   if a<t<=c,
    Y/M <= c/t + a/[t(t-1)]           if t<=a<=c.

For M=0 interpret as Y=0. Thus mass(C)=M-Y has the corresponding lower bound. All three bounds are exact for a double star with those branch counts. In particular t>=3 has a genuine geometric distinction: every nonstar boundary skeleton loses at least M/t compared to the unrestricted b-boundary mass brake. The best possible nonstar negative mass is (b-t-1)M/t, for every b>t. A star retains the unrestricted (b-t)M/t. The t=2 exception permits a full-brake double star.

## Proof

The b exterior branch masses y_i are nonnegative by unary positivity, and any at most t of them have sum <=M (cut those edges; remaining component is nonnegative). Let X_A and X_B be the signed masses on the two entire sides of the internal seam, including their exterior branches, so X_A+X_B=M. Cutting the seam and at most t-1 A exterior branches shows that their mass sum is <=X_A; the analogous bound holds on B. Consequently for the average exterior masses u on A and v on B,

    min(a,t-1)u + min(c,t-1)v <= M.

If c<t this is Y<=M. If a<t<=c, then v<=M/t by t-cut positivity within B, giving Y<=M+(c-t+1)v <= (c+1)M/t. If t<=a<=c, both u,v<=M/t and u+v<=M/(t-1). Thus Y=a(u+v)+(c-a)v<=a M/(t-1)+(c-a)M/t.

For t>=3 the second case loses (a-1)M/t from bM/t, at least M/t. The third loses a(t-2)M/[t(t-1)]>=M/t. The first loses (b-t)M/t>=M/t. An augmented skeleton with at least two branching vertices has an edge separating at least two leaves on each side; conversely if no such seam exists the skeleton has one branching vertex after degree-two paths are suppressed.

## Exact witnesses

Construct two adjacent hubs with a and c private leaves. For a,c<t, assign all mass positively to leaves and zero at hubs, so Y=M. For a<t<=c, assign A leaves total M/t, evenly or in any nonnegative distribution; each B leaf has M/t. Give entire A side mass M/t, B side mass (t-1)M/t; hence A hub has zero, B hub carries the residual. For t<=a<=c, assign each A leaf M/[t(t-1)], each B leaf M/t, with the same side masses as above. At A the B-side seam mass is (t-1)M/t and at most t-1 A leaves sum <=M/t; at B the A-side seam mass and every leaf equal M/t. For every local star cut through order t, the removed branch masses sum <=M. All cuts of order <=t are nonnegative by the boundary-skeleton decomposition (or the peer's unrooted local criterion). The prescribed Y attains equality in each case. Integral witnesses exist whenever M is divisible by t(t-1): when a<t distribute M/t integrally among its leaves, zeros allowed. The sharp nonstar bound follows by taking a=2,c=b-2 if c>=t; when b=t+1 use the first case.

Integer refinement: v<=floor(M/t) when c>=t need not hold for the average; instead the sum of the largest t entries is <=M, and the smallest c-t entries are <=floor(M/t). In particular the real bounds may be rounded down for Y, but exact residual tariffs are not asserted here.

## Finite check and related mechanisms

A deterministic signed-tree replay (sizes 5 through 12, 120 trees each) enumerated connected sets and internal seams. For each eligible t>=3 and b>t with all order-t cells nonnegative, tested the universal sharpened nonstar brake. 691 eligible checks, two genuinely negative nonstar cells, zero failures. Exact symbolic witnesses above cover all parameters. 

Three archive connections:
* [Exact staircase tolerance and shared tails](https://github.com/eliottcassidy2000/math/commit/dfd40a1851eef2f6d7d2615642c3b45ccba71cc5): keep a named threshold through all overlapping constraints. Here the two complementary seam readouts have a common sum M, charging a loss that the raw b-cut threshold misses.
* [Dual exit trees and integral gluing](https://github.com/eliottcassidy2000/math/commit/baaeae7207adf380207d4879092f276f8547d8dd): shared-line gluing imposes a budget on complementary shores. The signed mass seam is a one-dimensional linear analogue, with an exact integral ladder at t(t-1).
* [Fifth-leg tree seam law](https://github.com/eliottcassidy2000/math/commit/1367f52ba6e71791a779a802da58666c94775b61): partition by named shore, not just aggregate degree; here the two-shore sizes a,c determine a genuinely stronger tariff than b.

For actual Gilbreath, it would be necessary to show prime-gap comparison events represented by signed cut cells with bounded t and control their total M; this is not established. The theorem does not settle Gilbreath, Fermat-five, planar Keller, or absolute-shtuka gluing.
