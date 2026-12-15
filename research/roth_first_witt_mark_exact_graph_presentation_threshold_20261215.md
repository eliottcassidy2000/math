# A marked first-Witt torsion class lifts to an actual cheaper graph presentation

Let a be the balanced head weight, c<da the output head weight, and Δ=da−c. Use the notation of [the exact first-graph axis torsion](https://github.com/eliottcassidy2000/math/blob/605c974487b1d9083f288b23bc402831c6ab1dd9/research/roth_first_higher_witt_graph_exact_vertical_torsion_20261215.md). In particular E=(p+1)(d−1), H=∏_i L_i is the scalar polynomial built from the marked branch factors, and the actual (ungraded) graph equations are z=F and w=G. Fix nonnegative integers s,t.

For the **same** polynomial x^s y^t H in the graph:
- If s+t<E, there is no lighter presentation than its visible input weight a(s+t+dp).
- If s+t≥E, there is an explicit presentation with weight at most a(s+t+dp)−Δ. It uses only the first two output coordinates, linearly.

This follows by interpolation. With Q_i=H/L_i, multiplication by x^s y^t acts on the ith branch as r_i^s y^(s+t). Put m=p(d−1), so G evaluates to y^m L_i. If s+t<m then membership in (G) fails by the y-adic order on each branch. Otherwise membership in (F,G) is equivalent to (r_i^s y^(s+t−m) Q_i)_i lying in the branch-value lattice. Its top interpolation coefficient at y=0 is still nonzero after multiplying the rows by r_i^s: at u=r_i^p v there is only one nonzero term and r_i≠0. Thus membership occurs exactly for s+t−m≥d−1. Below that cutoff the initial-form computation rules out *any* lighter graph presentation, even one using arbitrary polynomials in z and w.

At or above cutoff, invert the Vandermonde matrix with each slot j divided by y^j, giving a row K with those exact branch evaluations. This is polynomial and has input weight a(s+t), since the y^p correction and u,v have weight pa. The branch identity gives x^s y^t H−G K=F A with A of input weight a(s+t+dp−d). The identity in the actual graph is therefore
```
x^s y^t H = w K + z A.
```
The two terms are cheaper than the visible input by pΔ and Δ, respectively. All identities descend from the splitting field because the branch prescription is Galois-equivariant and the polynomial remainder of x-degree <d is unique.

This explicitly lifts the named graded torsion class to a mixed output presentation. It does not yet fit the original degree caps and low-weight relation rows in [M56484](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56484.lean#L78-L101), and does not supply nonzero evaluation there. In particular, even if the balanced two-factor mark pays s+t≥E, the extra H has visible input weight dp·a; the saving Δ cannot on its own establish the released Roth cap. This supplies a sharp control for that candidate, and separates the existence of graph compression from being able to afford it.
