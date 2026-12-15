# Exact Smith profile of the first higher Roth graph for a binomial form

This refines the [exact vertical torsion depth](https://github.com/eliottcassidy2000/math/blob/605c974487b1d9083f288b23bc402831c6ab1dd9/research/roth_first_higher_witt_graph_exact_vertical_torsion_20261215.md) for the actual good binomial family F(X,Y)=X^d−Y^d, d≥2, p>d. The first graph equation occurs in the [released Roth relation](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M75506.lean#L99-L116). This is a calculation in the discounted first graph quotient, not a proof that the terminal two-stage witness uses any of these torsion directions.

Use raw heads x,y, higher donor digits u,v, and set K=k(u,v), where k is the residue field. Work over the DVR K[[y]]. The equation F=0 gives a free rank-d algebra on x^i, 0≤i<d, with x^d=y^d. The nonlinear carry C_F vanishes on that equation: writing T=x^d and S=y^d, the integral polynomial (T^p−S^p−(T−S)^p)/p is divisible by T−S (it vanishes identically at T=S). So the surviving second-coordinate graph equation is multiplication by
```
G = d [x^(p(d−1))u − y^(p(d−1))v].
```
There are no endpoint degeneracies or accidental coefficient specializations over K.

Put m=p(d−1) and j≡−p mod d, 1≤j<d. In the basis x^i, the matrix has exactly two entries per column: a diagonal −dv y^m and a shifted entry du y^(m+i−(i+j mod d)) in row (i+j mod d). Its shift exponents are m−j on the d−j nonwrapping edges, and m+d−j on the j wrapping edges. Since gcd(j,d)=1, the bipartite row-column graph is a **single cycle of length 2d**, alternating diagonal and shifted edges.

## Exact formula and a short algorithm

For every t<d the valuation of the ideal of t-minors is the minimum weight of a t-edge matching on that cycle, using the exponents as weights. Any minor with two different perfect matchings would contain an alternating cycle in their symmetric difference. The only possible cycle is the full one, so every nonzero proper minor has exactly one determinant term, and all its coefficient factors are units. At t=d the two determinant terms both have weight dm; their coefficients are distinct degree-d monomials in the independent u,v, and their sum or difference is nonzero. Thus the valuation at full rank is dm. The successive differences are all the Smith exponents. This can be computed by choosing t nonadjacent edges of the 2d-cycle, splitting according to whether the first edge is included, and using the path recurrence D(n,t)=min(D(n−1,t),D(n−2,t−1)+weight_n). It gives the full profile at every p mod d without evaluating symbolic minors.

Two sharp closed forms:
- If p≡−1 mod d, j=1. The first t≤d−1 minima use only the low shift edges and have valuation t(m−1). The complete profile is m−1 repeated d−1 times, then m+d−1.
- If p≡1 mod d, j=d−1. There is one low edge with weight m−d+1 and it can be joined to any t−1 of the d−2 diagonal edges avoiding its endpoints. This gives valuation tm−(d−1) for all t<d, since no other edge has weight below m. The profile is m−d+1, then d−2 copies of m, then m+d−1.

For degree 5 these normalized profiles (subtract m from each entry) are (−1,−1,−1,−1,4) at p=19 and (−4,0,0,0,4) at p=11. The last torsion layer and total length agree after normalization, but the intervening marked module differs. The full graph order still has the weights and both donors; setting them to zero makes this calculation disappear.

For the reconstruction, this shows that retaining one highest torsion cutoff (or the determinant order) is not enough to transport the first graph module. Our [fiber-affine criterion](https://github.com/eliottcassidy2000/math/blob/bffa35cedf6642089dc587391198da4392948a47/research/witt_fiber_affine_returns_exact_mixed_newton_code_criterion_20261215.md) asks when a proposed move preserves a specified read space. Here on the graph itself the named matrix support eliminates the signed-minor cancellation question at proper sizes. It does not make the terminal Witt constraints identical to this graph quotient, nor supply a witness which evaluates nontrivially on them.
