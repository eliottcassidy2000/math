# Erdős #151: a linear free-edge budget at the quadratic boundary

Call a set safe if it contains no ambient maximal clique of size at least two, and an edge free if it lies in no triangle. If G has at most k free edges, k≥2, maximum degree d≥2k+4, and n≥floor(d²/2), then some maximum-degree open neighborhood extends by one vertex to a safe set. In particular three free edges are allowed from degree ten, and four from degree twelve. This is a restricted theorem toward [Erdős #151](https://www.erdosproblems.com/latex/151). It extends the [two-free-edge receiving-link proof](https://github.com/eliottcassidy2000/math/commit/b151390efc9f53909dd76e9dc53af39292372406) without classifying all residual link forests.

## Incidence ledger

Suppose no maximum-degree neighborhood extends. Write S=N(v), U=V\(S∪{v}), u=|U|, F=G[S] for any maximum-degree v, and let ε be 0 or 1 according as d is even or odd. If f≥1 free edges touch v, the nonisolated sites in F send at most (d−f)(d−2) incidences to U. Apart from at most k−f exceptional exterior vertices having a free edge into S, every exterior site needs two neighbors forming an edge of F (otherwise it extends S safely). Thus the lower bound is 2(u−k+f). Its difference from the upper bound is at least fd−2k−2−ε>0. Hence no free edge touches any maximum-degree vertex and F always has minimum degree one.

Let b≤k be the number of exceptional exterior sites, D the sum of ambient degree deficits on S, and E the sum of d_S(w)−2 over ordinary exterior sites plus d_S(w) over exceptional ones. Write X=2|E(F)|−d for link excess. Counting S-to-U incidences gives
    D+E+X ≤ 2+ε+2b.
Also E≥b and D≥1 if b>0 (a free endpoint in S is below maximum degree). Put W=D+E−b.

No isolated P3 is possible in F: its two leaves send at least 2(d−2)−D outside incidences and its center at most d−3. Their difference is at most E. At an ordinary exterior site missing the center the required link edge avoids the leaves; at one seeing the center subtract the center incidence. Exceptional sites pay all their incidences. Thus d−1≤D+E, contradicting d≥2k+4 and the displayed budget (use d≥2k+5 at odd order).

## The directed witness contradiction

Remove the isolated edges of F and call the remainder R. Each component of R has size at least four and excess at least size−2, so |R|≤2X. The number of ordinary exterior sites with exactly two neighbors in S is at least u−E. Those using an edge of R cost two R incidences apiece, so their number is at most
    (|R|(d−2)−X)/2 ≤ X(d−2)−X/2.
Let t be the number of isolated edges of F used by the remaining thin sites. Each carries at most d−2 such sites. Consequently
    2t ≥ d−2X+(X−2E−2−ε)/(d−2).

Draw a directed arrow v→a for each full-degree endpoint a of one of these used isolated edges ac. Then a sees v as a leaf in its own link and c as its nonleaf neighbor (the thin exterior witness supplies the other edge at c). Thus the outgoing count is at least 2t−D. Every such full-degree leaf needs an exterior neighbor missing its link parent, since the leaf sends d−2 exterior edges and its parent at most d−3. At ordinary exterior sites, these leaf assignments cannot use either endpoint of the required link edge. At exceptional sites they cannot use at least one marked deficient neighbor. The receiver count is therefore at most E−b. It is enough to prove 2t>W at each center.

For b=0 put F0=2X+W+(2E+2+ε−X)/(d−2). Since E≤W and X≤2+ε−W, F0≤4+2ε−W+3W/(d−2)≤6<d. For b>0, E≤W+b−1 and X≤2+ε+b−W, so
    F0 ≤ 4+2ε+2b−W+(3W+b−2)/(d−2).
This decreases with W≥1. At even d it is strictly less than 2k+4; at odd d it is less than d unless d=2k+5 and b=k. In that last case W≥2 also works, since at W=2 the extra fraction is (k+4)/(2k+3)<1 for k≥2. At W=1 the same expression is strictly below d+1, giving 2t>W−1=0, hence 2t≥2>W by integrality. The claimed strict inequality holds in every case. Summing over maximum-degree vertices contradicts the fact that total outdegree equals total indegree.

The useful scale is linear in the number of exceptional edges, not a finite enumeration of all links. The one-degree gap below this range remains open by this argument.
