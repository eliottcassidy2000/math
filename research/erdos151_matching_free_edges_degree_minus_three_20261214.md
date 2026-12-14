# Erdős #151: a matching of six free edges is allowed at order 40 and degree 9

A set is safe if it contains no ambient maximal clique of size at least two. An edge is free if it lies in no triangle. If the free edges form a matching of size at most f, f≥5, then at d≥f+3 and n≥floor(d²/2) some degree-d open neighborhood extends to a safe set. This buys one edge over the [matching d−4 result](https://github.com/eliottcassidy2000/math/commit/a77882001acbb8a74ffde94c3b4f2afa55f2e579), independently proved by Hardy. At n=40,d=9 it allows a matching of six. The unrestricted [Erdős #151](https://www.erdosproblems.com/latex/151) remains open.

Only d=f+3 needs proof. Suppose no maximum-degree neighborhood extends. Use S=N(v), U=V\(S∪{v}), F=G[S], and ε=d mod2. As in the previous proof, ordinary exterior sites must see a link edge, and an exterior site is exceptional if it sees S through a free edge.

## No maximum-degree endpoint

Use the same ledger: b exceptional sites, D degree deficits in S, E the exterior surplus, X=2|E(F)|−d≥ε. Then D≥b, E≥b, and D+E+X≤2+ε+2b. Every maximum-degree site's link therefore has excess ≤K=2+ε. Clean sites in U can use at most K incidences at each full-degree S site and at most d−3 at each deficient one. Summing gives
    2|U| ≤ dK+2(D+E)+(d−5−K)D.
Here d−5−K≥0 because f≥5, and the odd case has f even≥6. Use D+E≤2+2b and D≤2+b. At b=f this upper bound exceeds the minimum d²−2d−2−ε for 2|U| by only one (even d) or three (odd d). If b<f, dropping b by one improves the upper bound by at least four; and if X>ε, its parity forces two more units, lowering the bound by at least four. Hence at *every* degree-d center b=f and X=ε.

Now each free edge crosses V's neighborhood boundary at every degree-d center. At the current v, let m be the number of full-degree sites inside S. For each of the f free edges xy with x∈S,y∈U, every such site a sees one of x,y (as the edge also crosses its own neighborhood). There are at most deg_F(x) sites seeing x and at most d_S(y)−1 full-degree sites seeing y, excluding x, which is deficient. Summing over the distinct endpoints gives
    fm ≤ f+X + (E−f) = X+E ≤ f+2+ε.
Thus m≤1. On the other hand D≤f+2<d forces m≥1. Now D≥d−1=f+2, so D=f+2 and E=f. Every exceptional y sees only x in S. Hence the unique full-degree site a of S must see all f marked inside sites x in its link, but X=ε makes F a matching with at most one three-vertex path, of maximum degree two. Contradiction.

## A maximum-degree endpoint

Choose v on its unique free edge vx. In T=S\{x}, the link has minimum degree one. Any exceptional exterior vertex still has a neighbor in T, because the free edges form a matching and x is already paired at v. Write D_T for deficits in T and X_T for the link excess relative to minimum degree one. Cross incidences give
    2|U|−b ≤ (d−1)(d−2)−D_T−X_T.
For even d=f+3 the left side is already at least (d−1)(d−2), and |T| odd forces X_T≥1. For odd d=f+3 the slack is at most one, so X_T=0 (parity), F[T] is a matching, and b=f−2 or f−1. Apart from at most one surplus exterior incidence or one deficit (not both), every ordinary exterior site sees exactly a matched pair in T and every exceptional one sees just its marked endpoint.

Choose an unmarked full-degree c∈T whose matched pair is not spoiled by the possible surplus incidence. Such a c exists: there are at least three unmarked sites, one deficit removes at most one, and one surplus spoils at most one matched pair. For an ordinary surplus site there are two endpoints of a required matching edge plus one extra endpoint, which is the only pair it spoils. For an exceptional surplus site, its marked endpoint alone would not spoil its unmarked mate's neighborhood (that mate cannot see the site because the marked edge is free); only the extra endpoint's pair need be excluded. Thus every exterior neighbor of c is ordinary and sees its mate a too. The mate is universal in G[N(c)], giving X_c≥d−2. The only crossing free edges at the new center can be vx, a's own mark if present, and a possible single free edge not already accounted for by vx and the b marks. Therefore b_c≤3. The elementary ledger at c, which has no free edges, gives X_c≤2+ε+b_c≤6, but d−2=f+1≥7 in this odd case. Contradiction.

The role of the matching is exact: each exception charges a different deficient endpoint, and the boundary condition b=f at every full-degree center makes a second center see all exceptional pairs from the other side. No restriction on clique number is assumed.
