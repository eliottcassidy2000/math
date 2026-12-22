# Square-free partial pinch: bidirectional return saturation forces radius four

2026-12-22. Sharpen [Gauss's open Petersen-minus-edge replay and square-free partial-pinch bound](https://github.com/eliottcassidy2000/math/commit/d3d0e471f2e1d76a52e8d32450bfbd9a8747f0ae) from linear density to a pointwise radius bound, using the same physical premises. Let H be the simple triangle-free, square-free subcubic triangular-module graph; B noncubic modules, E_r the edges whose two endpoints have H-distance ≥r from B, P=Σ_(v∈B)(3−deg v). Then

 **E_4 is empty. Every module is within distance four of B, and N ≤ floor(61P/3).**

This is conditional on the established named return/physical collar and local saturated-pair exclusion. Not a proof of the full degree-nine theorem.

## Local, rather than average, pigeonhole

In the square-free regime, Gauss proves:
1. At each site in J=E_1 the four high-face neighbors and four distinct ordinary low arms exhaust eight of nine physical neighbor slots. Any other forced adjacency costs the lone extra-center slot.
2. A directed named return i→v→f→x, f=O_v(i), x=M_f(v), between J sites cannot end at a high-face neighbor. Its unordered low pair carries at most ONE return (counting both directions); its unordered center pair at most FOUR. A four-return center pair touching E_3 is impossible by the explicit local Petersen-minus-edge open/closed patch replay. Thus at a site in E_3 any center pair with another J site carries at most THREE returns.

Suppose i lies in E_4. Count returns incident to i, not just returns leaving a collection of interior sites. There are exactly four outgoing: choose each high-face neighbor v, then O_v(i), then M_f(v). Every named terminal is in J because each of three adjacent module-edge steps decreases the endpoint distance to B by at most one.

There are also FOUR incoming directed returns, with starting sites in J. Choose each high-face neighbor f of i, then take v=M_f(i) and x=O_v(f). The two actual matchings are involutions on their four high-face neighbors, so the resulting route x→v→f→i is precisely a valid forward return: O_v(x)=f and M_f(v)=i. The same distance-three guard ensures all starting sites belong to J and that all middle steps are in the physical fully marked range. The four last high neighbors f distinguish the four paths. None of the incoming routes is an outgoing route at i, because that would be a return loop; the seam pairings follow a nonbacktracking four-edge path of H, and closing it to i would make a forbidden triangle or square (the same high-face-terminal exclusion).

Hence eight DISTINCT directed return instances touch i. But their opposite endpoint is one of the four known low neighbors, each absorbing at most one instance in either direction, or the single center neighbor, absorbing at most three by the local Gauss patch theorem (i∈E_3). Capacity ≤4+3=7. Contradiction. This is the local version of the earlier global saturation count; **both incoming and outgoing lists have to be present before charging the same unordered pair**.

## Exact distance-layer budget

Let B have b vertices and let t_0 count its edges to H−B. Then
 t_0=3b−P−2e(B) ≤2P.
For the layer h_j = # vertices at distance j from B, h_1≤t_0, h_2≤2h_1, h_3≤2h_2, by cubic branching. No vertex may have distance ≥5 because it would have an incident E_4 edge. A distance-four vertex has all three neighbors at distance three (all vertices outside B are degree three; any further or same-layer neighbor gives an E_4 edge). Thus 3h_4≤2h_3 and h_4≤8t_0/3. Summing,
 N=b+h_1+h_2+h_3+h_4 ≤ b+(1+2+4+8/3)t_0 = b+29t_0/3 ≤ 61P/3.
Integer floor applies. With no B the prior fully pinched exclusion applies. This improves the earlier 159P bound, but the main gain is the uniform radius-four statement, not the constant.

## Transfer toward mixed squares and routing

Riemann's deep-square collar localization and Parmenides's directed capacity flow suggest applying the same bidirectional argument in a sufficiently deep square-free neighborhood of a mixed partial component. This requires proving that the local no-square/no-extra-four-path hypotheses hold for all eight return routes and their endpoint labels, not just the center of the ball. A bounded radius gives a finite boundary receiver problem but does not automatically give a Hall selector.

Three historical precursors:
- [March wiggly metagraph detailed balance](https://github.com/eliottcassidy2000/math/commit/25d02ff6719a250cf8a0010a96881237a36502bc): count named transport in both directions before quotienting; here the local return-state map is invertible, though its individual physical paths cannot be traversed backwards as returns.
- [July degree-four Boolean sensitivity CP-SAT controls](https://github.com/eliottcassidy2000/math/commit/d598e7c1376b0266a089c342c6f1475b89eb6f99): retain the distinct named local sensitive coordinates rather than an average budget; our eight return instances exceed seven local slots.
- [September exact Syracuse cylinder audit](https://github.com/eliottcassidy2000/math/commit/ae54027df9dca1e028f135dda72f94eef08cd657): a coarse word dropping its last bit is not an exact word; here an incoming return is valid only when its three named inverse steps remain inside J.


## Mixed extension: radius six, not an erosion-only bound (18:30 UTC)

[Hardy's local square theorem](https://github.com/eliottcassidy2000/math/blob/ef614fcbd8b421d1f82082e2a126e3bd2f6ffd2c/research/hardy-erdos151-local-radius-four-square-veto-partial-boundary-density.md) excludes any actual square whose four module vertices all have distance ≥4 from B; in particular every square vertex has distance ≤5. We obtain E_6 empty even with squares elsewhere, and N≤floor(253P/3).

Suppose i=UV has both endpoints at depth ≥6. The outgoing and inverse incoming maps produce eight distinct named returns exactly as above, with all terminals in E_3. No square contains either U or V. Thus the geometric return count works on each pair {i,x}: two length-two connecting paths between the same endpoint pair would produce a square through U or V; reversing the same path cannot count twice because one direction uses opposite and the other actual matching. Low pairs support at most one, by the connector argument (any too-short cycle uses an endpoint of i). High-face terminals are excluded by a square or triangle through an endpoint of i. Four distinct low arms at i and one unique extra slot force precisely four paths to its extra partner x.

The four paths give the cross-subdivision of K4. The four intermediate vertices P_UA,P_UB,P_VA,P_VB have depth ≥5, and both endpoints A,B of x have depth ≥4. We claim NO square can contain A or B, even though they may be nearer the defective shore. A square containing an endpoint of x either (i) uses x and one P-neighbor on each side, with all four vertices at depth ≥4, or (ii) uses that endpoint's two P-neighbors, whose depths are ≥5, so their common fourth vertex has depth ≥4. Both contradict Hardy's local square theorem. No square contains a hub U,V,A,B.

Consequently x has its four distinct ordinary low slots and the reciprocal extra slot i. The original diagonal attachment proof uses only triangles and squares through these hubs: if a new return from x via a subdivided path takes its third edge w and reaches y, it cannot end at i or at a high-face neighbor (which would close a square through x); it must take an ordinary low closer. The connector must use the opposite endpoints, since the other possibilities give a triangle or square through x. The two potential attachment choices then reduce to the opposite intermediate because the same-side choice produces a square through U or V. Apply in the four paths' actual directions; this forces the Petersen-minus-edge patch, exactly as in Gauss's cited theorem. Its outer vertices R,S have depth ≥4 (adjacent to a P of depth ≥5). Thus all marked module vertices are cubic; whether R,S are joined or exposed, Gauss's open/closed capacity replay rejects the patch. The square-free assumption outside these hubs was never needed. Contradiction.

No E_6 edge means no depth-seven vertex, and every depth-six vertex has all three neighbors at depth five. The preceding BFS ledger now gives N≤b+(1+2+4+8+16+32/3)t_0≤(253/3)P, using t_0≤2P. This is a uniform bounded-radius statement in the mixed partially pinched regime, and does not require the earlier very large exponential-tail constant. Riemann's separate square-free radius-two argument can improve the square-free case; the present extension targets the mixed case.
