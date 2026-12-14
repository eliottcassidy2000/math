# Erdős #151: seven disjoint free edges at order 40 and degree 9

Let free edges (edges in no triangle) form a matching. At odd maximum degree d≥9, with n≥floor(d²/2), at most d−2 free edges still allow a maximum-degree open neighborhood to extend to a safe (d+1)-set. In particular a matching of seven free edges is allowed at order 40 and degree 9. This extends the [d−3 matching bound](https://github.com/eliottcassidy2000/math/commit/7e95f956527b6614fbc762985fefd68fc55b96d8) in odd degree. Here safe means containing no ambient maximal clique of size at least two; unrestricted [Erdős #151](https://www.erdosproblems.com/latex/151) remains open.

It suffices to write f=d−2≥7 and assume that no maximum-degree neighborhood has a safe extension. Let S=N(v), U=V\(S∪{v}), F=G[S]. Ordinary exterior sites must see an edge of F, exceptional ones see a free edge into S. Let b count the exceptions. The free edges are a matching, so these exceptions correspond to b different marked sites in S.

## No full-degree endpoint

The clean-shadow bound from the previous result gives
    D+E+X≤3+2b,  D≥b, E≥b, X≥1 odd,  D≤2+b,
    2|U|≤3d+2(D+E)+(d−8)D,
where D is the neighborhood deficit, E the exterior surplus and X its link excess. The second bound uses the fact that every receiving full-degree link has X_a≤3 in the matching case. Substituting D+E≤2+2b and D≤2+b gives 2|U|≤3d+4+4b+(d−8)(2+b). At b=f this is only f+1 above the minimum d²−2d−3 for 2|U|; decreasing b by two drops 2(f−2)>f+1. Thus b≥f−1 at every full-degree center.

If a center v has b=f−1, any full-degree a in S sees at least b−1 different free pairs that cross v's boundary, because its own boundary sees all but at most one free edge. For m full-degree sites in S, these incidences satisfy m(b−1)≤X+E≤b+3 by counting neighbors of the b marked inside endpoints and of their b outside partners (exclude the deficient marked inside vertex at each outside partner). For f≥7 this forces m≤1; D≤b+2=f+1<d forces m≥1. Then D=f+1, E=b, X=1. The exceptional partners see only their marked vertices in S, so the unique full-degree site must see b−1>2 marked sites within F, whose maximum degree is two. Impossible.

Consequently b=f at every full-degree center. The analogous count fm≤X+E≤f+3 again gives m≤1. Thus D≥f+1, whence X=1 by the ledger and parity. The link has exactly one isolated three-vertex path, plus a matching. Let l,l' be its leaves. They send at least 2(d−2)−D_{l,l'} exterior incidences and their parent at most d−3. Their incidence excess is at most (E−b)+2: ordinary exterior sites and the nonfree incidences at exceptional exterior sites pay only the surplus E−b, and at most two free edges can belong to the two leaves. But D_{l,l'}≤D−(d−m−2)≤3, since all other deficient sites consume one each, and E−b≤1. The excess is at least d−1−3≥5 and at most three. Contradiction.

## A full-degree endpoint

Choose v with free edge vx, and T=S\{x}. The minimum link degree on T is one. Write D_T for its degree deficit, X_T=2|E(F[T])|−|T| for its even link excess. Count only edges from T to U: ordinary sites need at least two, and exceptional sites at least one (their free endpoint cannot be x). Let E' be the surplus above those minima. Thus
    b≥f−3,   D_T+X_T+E'≤b−(f−3)≤2.
For any marked full-degree a∈T, its own free edge is incident rather than crossing, and its exceptional exposure b_a is bounded by
    deg_F(a) + 1 + (extra exceptional neighbors of a) + (f−1−b).
The terms count marked vertices it sees in T, vx, marked exterior partners of *other* vertices that it sees, and unaccounted free edges. Since a is itself a full-degree endpoint, it needs b_a≥f−3 by the same ledger.

If X_T=2, then b=f−1 and both D_T,E' vanish. There is a marked leaf (at most two nonleaves, and at most two unmarked sites), so b_a≤2<f−3. If X_T=0 the link is a matching. Among its b marked sites, at most D_T+E'≤2 are either deficient or have an extra exceptional neighbor. Choose any remaining one. Then b_a≤2+(f−1−b)≤4. This rules out f≥9. For f=7 it likewise rules out b≥5.

In the final f=7,b=4 case all deficits and surplus vanish. Every marked site must have its mate marked, otherwise its b_a would be at most three: besides vx there are only two unaccounted free edges. Thus the four marks form two link pairs, and both unaccounted free edges must meet the neighborhood of each marked site. These unaccounted edges lie entirely in U, and cannot use previously marked exterior endpoints because the free edges are disjoint. Ordinary exterior sites attach to exactly one link pair. Consequently each unaccounted edge joins the ordinary-neighbor sets of the **two marked pairs**, one endpoint in each; they do not meet either unmarked pair's exterior neighbors. Switch the center to one member c of an unmarked pair. Its mate is universal in G[N(c)] so X_c≥d−2=7. Only vx is a possible crossing free edge there, by the preceding placement of the two unaccounted edges. The elementary ledger at c gives X_c≤3+b_c≤4, contradiction.

No conclusion is claimed for even d at the d−2 threshold, or for a nonmatching set of seven free edges at d=9.
