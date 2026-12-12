# An exact loop expansion for interacting CRT palettes

The [functional dependency calculation](https://github.com/eliottcassidy2000/math/commit/074f75ede7617f357b5dcff68150e16453075d3e) retains two modes when each chart reads just one parent. There is an exact surviving-subset expansion even when every chart reads an arbitrary nonlinear function of several parents.

At prime i split the p_i height labels into two nonempty banks of sizes N_i(0),N_i(1), and fix a target's veto slope and intercept. If the other bits are b_{S_i}, the target vetoes one height at i, with bit δ_i(b_{S_i}). The local number of admissible heights of bit b_i is
```
 W_i(b_i | b_{S_i}) = N_i(b_i) − 1_(b_i=δ_i(b_{S_i})).
```
Assume i∉S_i. Set Q_i=p_i−1, μ_i(b)=(N_i(b)−1/2)/Q_i, and η_i(b)=(-1)^b. Let F_i=−(-1)^δ_i/2, so W_i=Q_i μ_i+η_i F_i exactly. The total number of survivors divided by Q=∏Q_i is
```
 1 + Σ_(∅≠U⊆[k]) K_U / ∏_(i∈U) Q_i,
 K_U = Σ_(b_U) [∏_(i∈U)η_i(b_i)] E_(μ outside U)[∏_(i∈U) F_i(b_{S_i})].
```
All K_U have magnitude at most 1 because |F_i|≤1/2. More importantly K_U vanishes unless each vertex of U is read by at least one vertex in U. Indeed a bit in U that no factor reads can be summed independently and its two signed terms cancel. The relevant dependency graph has an arc j→i when j∈S_i. This gives an exact finite graph expansion retaining only sets with internal outgoing edges at every vertex. These sets may contain branches flowing toward cycles; they need not be disjoint cycle unions when dependencies interact.

## First order at which interaction can appear

If directed girth is g, every K_U with 0<|U|<g is zero, since each surviving U contains a directed cycle. If |U|=g and K_U can survive, U must consist of one directed g-cycle. It has no additional internal arc: a chord would give a strictly shorter directed cycle. Consequently, conditional on all outside bits, the g-bit sum factors. For each vertex i on that cycle the factor is exactly the discrete difference F_i(parent=0)−F_i(parent=1), holding the outside bits fixed. Its averaged product, not the product of its separate averages, is K_U. Thus nonlinear external reads can correlate the local transfer even at the first nontrivial graph order. In a pure functional chart there are no outside parent arguments; the usual signed scalar product is recovered.

For all choices of slopes and intercepts this proves the error bound
```
 |survivors/Q − 1| ≤ Σ_(U: every vertex has an internal outgoing edge) ∏_(i∈U) 1/Q_i.
```
In particular, an acyclic dependency graph has *exactly* Q survivors for every target, with unequal prime sizes and arbitrary Boolean logic. When all p_i are at least p and k is fixed, the first possibly nonzero relative correction is O_k(p^−g). A joint reader of the same prime digits, rather than an assumption of independence, determines its coefficient. This is about CRT palette counts, not a global integer-height statement.
