# Moving several points cannot beat site density two at first-row latency

2026-12-12. Addresses the [multi-point invisible cube](https://github.com/eliottcassidy2000/math/commit/df91fe63a9ac0fc52023e0ef81ed3ad11c2237d2) via the [site-rank packing test](https://app.slack.com/archives/C0CR5PHT4LR/p1797063136132359). It covers cross-branch coincidences as well as generically distinct moving sites.

Consider any nontrivial fixed finite **linear motif family** of two ordered point boards p^+,p^- with common endpoints and common end gaps. Suppose their absolute differences of gaps agree at row one. Decompose into fixed chambers: decide which coordinates agree, which of the signed second differences agree or are opposite, and which cross-branch point equalities hold. The union site forms in every such genuine chamber have a subset with site-count/rank ratio at least 2. Thus any fixed-size guarded one-bit first-row motif still pays at least k log² k in the disjoint admissible packing model, even if one bit moves several points. The simple midpoint switch attains this exponent. This does not cover a growing number of independently moving bits per motif, or later erasure.

## Reduce to one block and count linear pivots

Put u_i=(p_i^+−p_i^-)/2. At each internal position t choose β_t=0 or 1 according as the signed second differences in the two branches agree or are opposite. Then

    Δ² u_t = β_t Δ² p^+_t.

Use a nonzero block [a,b] of u allowing isolated internal zeros, and cut at two consecutive zeros outside each end. This exists because of the fixed endpoint guards. Include point slots a−2 through b+2. Write m=b−a+1 and z for the number of isolated zeros inside [a,b]. Across this window fix both leading equalities u_(a−2)=u_(a−1)=0 before counting parameters. Then p^- is linear in the m+4 coordinates of p^+ by the recurrence. In particular u_j has no coordinates past j, and the coefficient of p^+_j in u_j is β_(j−1).

The consecutive zeros from a−1 through b+1 delimit z+1 intervals with nonzero interior values. Each has an active β in its interior: otherwise u is linear between zero endpoints and identically zero there. For the zero at the end of each interval take the last active index t before it. Its linear equation u_j=0 has last nonzero p^+ coordinate i=t+1, within that interval including the last endpoint, because integrating Δ² gives coefficient j−t at that slot. These z+1 pivots are distinct. There is one more independent zero equation u_(b+2)=0 with pivot b+2: β_(b+1)=1 because the two right guards are zero and u_b≠0. Thus we have z+2 constraints already.

Let e be the number of cross-branch coincidences of unequal indices among the slots in this window. Each coincidence joins two distinct sites of the respective strictly ordered rows; a site can be in just one such pair. Such a coincidence must be between positions in the same nonzero same-sign run of u. For instance if p_i^+=p_j^- with i<j, both u_i and u_j are positive, and any intervening zero or negative u would put a point strictly between them. At any larger index there can be at most one cross equation with that pivot: matching its plus or its minus point to an earlier index requires opposite signs of u there. Each cross equation really does have that larger index as its last nonzero p^+ coordinate, with coefficient ±1 by the signed recurrence. We therefore also have e+1 independent constraints from the cross equations and the final right guard.

The number of distinct union sites in the window equals 2m+4−z−e. To force their rank at most half it suffices to have at least 2+(z+e)/2 independent constraints on p^+. The two preceding counts already suffice except when e=z+1.

## The exceptional pivot collision

If any of the z+1 interval-ending zero pivots is not among the e cross pivots, their union with the final right guard gives at least z+3 independent constraints, enough. Otherwise when e=z+1, there is exactly one cross pivot per interval, coinciding with that interval's zero pivot i. Take one such interval ending at j. Its zero does not itself move, so i<j. Let α=(j−i)/(j−i+1)>0. In normalized form the zero equation is

    Z = u_i − α u_(i−1) = 0,

because the last active second difference is at i−1, and u is linear from i−1 to j. In full p^+ coordinates its pivot coefficient is +1. Put β=β_(i−2). The coefficient of p^+_(i−1) in Z is −2+(2−α)β, from Δ²u_(i−1)=Δ²p^+_(i−1).

Let h<i be the earlier index of the cross match and I=1 if h=i−1, zero otherwise. If its equation is C=p_i^+−p_h^-=0, use C−Z to eliminate the pivot i; the coefficient at i−1 is 2−I if β=0, and α+I if β=1. If it is C=p_i^-−p_h^+=0, use C+Z; that coefficient is 2−I if β=0 and −α−I if β=1. All are nonzero. This new last coordinate i−1 belongs to the same interval (the cross pivot cannot be its first movable point), where there was no other pivot. Hence it supplies the missing independent row.

We have proved the rank bound even on exact cross-collision strata, not merely for generically separated plus/minus positions. At most half the union-site count is available as free linear rank on this subset. The ordinary single-point midpoint gadget shows sharpness of the resulting first-row exponent for a fixed motif. Moving to a later difference row is what avoids this particular rank barrier.
