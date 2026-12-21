# A one-cell edit has three distinct effects on the anonymous Gilbreath crown

[Strict crown and monochromatic-corner law](https://github.com/eliottcassidy2000/math/blob/34e91285917a316559239d232ee72cd3a7fbdbb7/research/hadamard-gilbreath-crown-extreme-corner-torsion-tuning.md). For inventories a,b totaling K in m colors, the strict matrix is S(a,b)=1 iff every a_i+b_i≤K. Write r=mK and D=mK(K+1)/2−K². Its nonzero Smith list is 1^(r−1),D. Call an inventory pure if all K units have one color. For m≥3, K≥4, toggle any one cell, i.e. add ε e_a e_b^T with ε=+1 for a zero or −1 for a one. The new nonzero factors are:

* pure–pure: 1^(r−1), D+ε;
* pure–mixed (either order): 1^r;
* mixed–mixed: 1^r, D.

At K=8,m=3 these are rank 24 with torsion 43 or 45; rank 24 with no torsion; or rank 25 with torsion 44. At this size all three cases can occur for both signs. For instance pure a=(8,0,0) and mixed b=(1,7,0) give a forbidden cell; pure a and b=(0,7,1) give an allowed one. Two mixed inventories a=b=(7,1,0) are forbidden, while a=(7,1,0), b=(0,1,7) are allowed.

## Primitive witnesses for mixed inventories

The marginal map M sends a signed inventory table to its total and all one-coordinate counts. It has saturated image of rank r, and S factors through it with induced map injective over Q. By symmetry, the rational column and row spaces of S are precisely the additive functions on the inventory simplex.

If m≥4, pick two positive coordinates of a and two other coordinates, with all four distinct. Let u and v transfer one unit from each positive coordinate to one of the other coordinates, with disjoint support. Then δ_a−δ_(a+u)−δ_(a+v)+δ_(a+u+v) kills every marginal and has coefficient 1 at a. For m=3, K≥4, a mixed inventory is one unit transfer away from an interior inventory c: with two occupied colors, move one unit from the color with at least two into the absent color; with three, move from a coordinate with at least two into another. The six neighbors c+e_i−e_j have alternating signs around their hexagon. The signed sum has zero every marginal because each coordinate has 0, +1, −1 deviations once on each side. At a it has coefficient ±1. A pure inventory, by contrast, is the one-coordinate indicator of value K and annihilates the marginal kernel.

## Smith reduction

Take integral bases splitting the kernel and the saturated image of S, so S has just an r×r core with factors 1^(r−1),D. A mixed coordinate vector has primitive projection onto the free complement by the witnesses above; the same holds on the domain dual side. Put each such projection on one unit axis, then add a multiple of that unused row (or column) to the core rows (or columns) to remove the core part of the update vector. These operations leave S unchanged. Thus two mixed ends append an independent unit block. Two pure ends obey the previously established corner law.

For mixed a and pure b the update appends a row ±e_b^T on the core. Modulo any prime dividing D, the core has a one-dimensional kernel, and the strict-crown marginal proof identifies it by F_i(s)=λ for all i and s≥1, where F_i is the reversed marginal tail. In particular the coefficient at pure b=Ke_j is the value of m_j(K)=F_j(1)=λ, nonzero on a kernel generator. The appended row restores full rank at every such prime. The rank is r because the update still vanishes on the old domain kernel. Thus all r factors are units. Transpose handles the symmetric case.

The same argument works for m≥4, K≥2. This is a finite support-table result; it does not realize the toggle by actual prime gaps. It identifies a minimal marked measurement: one pure–mixed Boolean cell removes the integral ambiguity without increasing rational rank.
