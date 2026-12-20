# Fused jet height with mixed regimes and a movable degree cap

The [fused trapezoid calculation](https://github.com/eliottcassidy2000/math/blob/2b66dc007fa9de9fd2ad49c41087fe9c55ebfaca/research/gauss-bsd-finite-prime-height-kernel-frontier.md) gives the Chapter 15 net-credit optimum in the regime y≥ρ. Keeping the cut slope adjustable extends the exact relaxed model past the first degree cap and also handles y<ρ. The low-jet case does not arise from the manuscript's displayed parameters; the fused transfer itself remains a separate hypothesis.

Write ρ>0 for precision, y>0 for the jet threshold beyond the fused precision cost, t for the horizontal-to-vertical normal ratio, and v=max(ρ+y,tρ+y) for the required vertical intercept before block scaling. For z=(q+1)/L, the normalized height cost at q (before weight w=log(q)/(q+1)) is z² v²/t, and the degree cap is 2vz≤1. Since min v=ρ+y, the largest feasible z is 1/[2(ρ+y)]. There is no reason to freeze the supporting slope after the degree of the area-minimizing cut reaches one.

If y≤ρ, t=1 optimizes all feasible z. If y>ρ, the unconstrained optimum is t=y/ρ and is feasible through z=1/(4y). For larger z the best feasible slope is t=(1/(2z)−y)/ρ. Indeed, for 0<t≤1 the cost strictly decreases with t, while for t≥1 the slope-dependent cost is proportional to ρ²t+2ρy+y²/t, minimized at t=y/ρ. This gives the exact least cost:
```
y≤ρ:                         h_y(z)=(ρ+y)²z²,
y>ρ, 0≤z≤1/(4y):            h_y(z)=4ρyz²,
y>ρ, 1/(4y)<z≤1/[2(ρ+y)]:   h_y(z)=ρz/[2(1−2yz)].
```
The latter two branches agree in value and derivative at their join; the common derivative is 2ρ. The cost is increasing and strictly convex. For y>ρ, the final one-sided derivative is (ρ+y)²/(2ρ); for y≤ρ it is ρ+y. This corrects the earlier fixed-slope treatment of the high-jet cap: it is a bend, not a hard stop.

Across named primes with arbitrary depths y_q, maximize C=cρ Σw_q z_q subject to Σw_q h_yq(z_q)≤H₀. A single multiplier λ governs the exact relaxed frontier: choose z_q from h'_yq(z_q)=cρ/λ, or take its endpoint if the target derivative exceeds the endpoint derivative. Each h is explicit as above. When λ=1 and 0<c<1, no cap or slope bend is active: high jets have 2vz=c/2 and low jets have 2vz=cρ/(ρ+y)<1. Hence the previous Chapter 15 net maximum is unchanged; the added branch only affects frontiers allowing higher height charges. This is exact within the relaxed linear-support model, not a renewed arithmetic point-extraction argument.
