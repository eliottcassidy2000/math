# The first-interaction return series skips the very next cost

2026-12-11. Continue [the all-width chord unthreading proof](kaczynski_odd_clock_complete_allwidth_first_interaction_proof_20261211.md), with \(m=2q+1,\ H=2q,\ D=H-1\). **There is no first return of cost \(H+1\)** at any odd width. Writing \(\mu\) for the normalized Perron branch and \(x\) for the defect weight, its rooted renewal equation therefore begins
\[
 1=\mu^{-D}+x\mu^{-(H+1)}
     +(2^q-3)x^H\mu^{-2H}+O_m(x^{H+2}).
\]
This is an exact missing coefficient in the first-return series; it does not say the \(x^{H+1}\) coefficient of log pressure vanishes (the older saddle changes with \(x\)).

Use the notation of the all-width proof. The first positive move at pointer \(x_0\) has cost \(e\) odd, \(1\le e\le H-3\), and introduces the chord to \(y=x_0-e-1\bmod m\). Before reaching \(y\), the remaining positive moves, if any, are at even local times \(t_i\), with last time \(t_j\) (zero if none). Taking \(B\) at \(y\) either completes the isolated cost-one loop or spends total \(H\). Taking \(A\) at \(y\) spends \(D+t_j\). These facts do not assume the smaller budget; they only use the physical matching and the first visit to \(y\).

## A cost-one deviation cannot interrupt the unthreading

If \(B\) at \(y\) spends \(H\), follow its deterministic zero unthreading until a possible additional positive step. The remaining budget is one. On the zero route, the only nonadjacent pair encountered at each unthreading move is at a pointer immediately before the singleton. Taking its \(A\)-move instead would advance onto the singleton, ending the path. All other \(A\)'s on the route have good pairs and cost zero.

A positive \(B\) of cost one would require singleton at the relative slot \(H-1\). But after \(y\) is unthreaded, the singleton is at distance \(e\) from the next pointer. At successive unthreadings the new distance is \(t_i-t_{i-1}\), or \(H-e-t_j\) at the final one. All are strictly smaller than \(H-1\) in the interacting case (either \(e\ge3\) or \(t_j\ge2\)), and ordinary \(A\) decreases the distance between these steps. Thus a new unit cost is impossible: the route returns at cost exactly \(H\).

## The attempted \(A\)-detour at the far endpoint also fails

Taking \(A\) at \(y\) leaves at most \(2-t_j\). If \(t_j=2\), the only previous extra \(B\) was at \(x_0+2\), and the singleton is \(x_0+1\). After \(y\) the first nonadjacent endpoint is \(x_0-1\), joined to \(x_0+2\). Its mate and the singleton are at relative distances three and two, neither an allowed zero distance. So a zero continuation is impossible.

It remains \(t_j=0\), with two units still available. If \(e=1\) the \(A\) at \(y\) advances to the singleton and stops. Otherwise, as in the earlier proof, rotate to \(x_0-2\) and take the forced \(B\), exposing singleton \(x_0-3\) at pointer \(x_0-1\). Until this point a positive \(B\) cost at least \(H-e+1\ge4\), so no additional choice was possible. At \(x_0-1\) there are just two ways to reach and process pointer \(x_0\) within the two remaining units:
1. Take \(A\) at \(x_0-1\), then \(B\) of cost two at \(x_0\), leaving the single new bad chord \(x_0\)--\(x_0-3\).
2. Take \(B\) of cost one at each of \(x_0-1,x_0\), leaving chords \(x_0-1\)--\(x_0-3\) and \(x_0\)--\(x_0-2\).

An \(A\) at \(x_0\) would cost \(e\ge3\). In either available case, after \(x_0\) the singleton is \(y\). The zero route rotates to \(y-1\) and there must take \(B\), leaving singleton \(y-2\); all intervening pairs on that side are good. The first new bad endpoint encountered after \(y\) is \(x_0-3\). Its singleton \(y-2\) has relative position \(m-e\), neither 1 nor \(H\). The endpoint belongs to a nonadjacent pair, so neither move there is zero and there is no budget left. This rules out both ways. Because \(t_j\) is even, the cases exhaust the budget \(H+1\).
