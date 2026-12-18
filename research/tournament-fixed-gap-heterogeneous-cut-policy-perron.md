# The heterogeneous directed cut problem has an exact finite Perron policy

[Euler's sharp density threshold](./tournament-fixed-gap-directed-density-sharp-threshold.md) shows that uniform biased rates need only one spare particle and one spare vacancy: the two neighboring cuts prefer opposite occupations. With heterogeneous rates they can instead prefer the **same** occupation. Maximizing those neighbors separately can then give the wrong sign of the best contraction rate. Keeping their shared occupation budget gives a finite exact solution, for every particle count.

## One policy per physical context choice

Take m compressed sites with 0<k<m, right and left rates r_j,ℓ_j>0, and cut weights w_j>0. Define
```
F_j(w) = −(r_j+ℓ_j)w_j + max over feasible (a,b) of
  [w_(j−1)(ℓ_(j−1)(1−a)+r_(j−1)a)
   +w_(j+1)(r_(j+1)(1−b)+ℓ_(j+1)b)].
```
Here a,b are the actual occupations on the sites immediately outside the central adjacent pair, and absent neighbors contribute zero. Feasibility just means k−1 particles fit outside that adjacent pair with those specified occupations. The [adjacent-start drift formula](./tournament-fixed-gap-directed-cut-curvature-obstruction.md) shows that the exact optimal logarithmic infinitesimal rate among positive cut metrics is inf_(w>0) max_j F_j(w)/w_j.

A policy chooses one feasible occupation context **separately for each row**, not one simultaneous context across all bonds. Let T_P be the resulting tridiagonal Metzler matrix. Its immediate off-diagonal entries are all strictly positive. Then
```
inf_(w>0) max_j F_j(w)/w_j = max_P s(T_P),
```
where s is the largest real eigenvalue. The optimum is attained at a unique positive ray. This doesn't identify policies with simultaneous physical configurations; each row is a different worst adjacent starting pair, as required by the uniform transport coefficient.

## Constructive proof and finite convergence

Start with any policy P and its positive right Perron vector w (add a scalar multiple of the identity if needed). Improve by selecting the maximizing context in each row at this w. If any row improves strictly, the new matrix T_Q satisfies T_Q w≥s(T_P)w with a strict inequality in some coordinate. Pair with the strictly positive left Perron vector of T_Q to conclude s(T_Q)>s(T_P). Since there are only finitely many policies, this terminates at an eigenvector v satisfying F(v)=λv. Every other policy has T_Pv≤λv and so s(T_P)≤λ. Conversely for arbitrary positive w, the specific final policy gives max_j F_j(w)/w_j≥λ, using its positive left Perron vector. If equality holds, multiplying T_final w≤λw by that vector forces equality coordinate by coordinate; w lies on the same Perron ray. Thus the algorithm is a finite certificate, not an exchange of min and max by analogy.

For k=1 or m−1 there is only one feasible context per bond, so the same scheme collapses to the one-particle price matrix. At densities 3≤k≤m−3 all four interior contexts are available, and the independent neighbor maxima used in the original large-density formula are legitimate. The intermediate densities are exactly where a context budget can matter.

## Four sites: naive expansion becomes actual contraction

Take m=4,k=2 and rates (r,ℓ)=(1,2),(4,1),(2,1) across the three bonds. At the middle cut the two outside sites must contain exactly one particle. The contribution is max(2w₁+w₃,w₁+2w₃), not 2w₁+2w₃. The exterior rows are −3w₁+4w₂ and 4w₂−3w₃. At the positive optimal price, choose w₁=w₃=1 and w₂=(√13−1)/4. Each row has logarithmic rate **−4+√13<0**. If one illegally maximizes both neighboring occupations at once, the corresponding best rate is **−4+√17>0**. This is a sign reversal, not only a changed estimate. The negative actual derivative gives uniform exponential contraction at at least its certified initial rate for these weights by submultiplicativity; it does not claim exact decay at every positive time.

The applicability condition is a shared occupancy budget, much like the [two separately balanced Mondrian pockets](https://github.com/eliottcassidy2000/math/commit/547ec5230e02fa6c39427b652dd9968b37fb443c) require keeping their actual allocations. It is not an implication about a perfect partition. The new context solver concerns the local named tournament repair graph only.
