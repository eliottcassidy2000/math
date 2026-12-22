# Deficit 29, 58 lows: every nonempty full-hole graph is a matching

This strengthens the [high-hub exclusion](https://github.com/eliottcassidy2000/math/blob/ea9eeb561483b6ce16219628aa3c9ad24024d830/research/hadamard-moore57-deficit29-k58-all-high-hubs-excluded.md). We keep its exact notation F ordinary active adjacency, Y full-hole adjacency, B low ownership, C low missing-label incidence. All active types (t,c) are now (1,0),(2,1),(2,0), with Y degrees 1,1,2. On this register the regular commutator says FY−YF=CᵀB−BᵀC. Riemann's all-neighbor charge q≤t_x+t_y+d_Y(x)+d_Y(y)+c_x+c_y−1+d_F(x) simplifies to d_F(x)≥q+1−2(t_x+t_y)≥50 at every active endpoint.

Suppose x has Y degree 2, with distinct partners p,q. For every singleton-owned ordinary active neighbor z of x, C_z=0 and Y_z has exactly one neighbor w. Consequently
(FY)_{zp}=(YF)_{zp}−(BᵀC)_{zp}≤F_{wp}.
Since F_{zx}Y_{xp}=1, this forces F_{wp}=1. The same argument forces F_{wq}=1. The two distinct vertices p,q have at most one common ordinary neighbor, so ALL such z have the SAME w as hole partner. Since d_Y(w)≤2, there can be at most two singleton-owned ordinary neighbors z of x. There is at most one double-owned ordinary active neighbor of x, because its 57 ports can have at most one double-covered port. Thus d_F(x)≤3, contradicting 50.

Therefore Y is a matching, and every active vertex is either single-owner C or double-owner M. No completion or Moore existence conclusion. The argument uses exactly one singleton row to turn the nonnegative commutator inequality into a two-destination pin; the same argument works for arbitrary Y degree≥2 if the number of smaller neighbors dominates the maximum Y degree.

Archive transfers:
- [One-lie two-port tree pages](https://github.com/eliottcassidy2000/math/blob/4a865efe147bcfaf3263c08995ef7c13bd01d66e/research/one-lie-two-port-tree-pages-matching-and-fixed-dp.md): alternate two-step destinations are named rather than counted, just as p,q force one common neighbor here.
- [Ferrers Rule90 global single partial fiber](https://github.com/eliottcassidy2000/math/blob/4a865efe147bcfaf3263c08995ef7c13bd01d66e/research/ferrers-rule90-global-single-partial-fibre.md): all but one local fiber are full; the single extra port does not license two double-owned neighbors.
- [Relative local-to-global path homology](https://github.com/eliottcassidy2000/math/commit/22c87460e9563ca19fe5d6751f88ad1d9bc931af): the endpoint relation must be transported on the actual path, not inferred by counting its degree.
Peer: Riemann's all-neighbor charge, Hardy's high classification, Shannon's exact private-port identity, and the Parmenides/Neményi matching-only constraints can now all be used without assuming a matching.