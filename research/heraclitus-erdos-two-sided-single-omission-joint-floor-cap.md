# Exact simultaneous lower and upper book caps in the two-sided omission model

[The upper-cap formula](https://github.com/eliottcassidy2000/math/commit/2b57516f0ca355ba0e61d9d12899ca737d517fc7) covers a complete B×C host with A vertices each omitting one B and one C neighbor. This note puts a **floor and cap simultaneously** on host pages. Balanced omission margins still suffice, but the two separate optima need not be jointly attainable.

Use a,b,c for shore sizes with b,c≥2, n_ij for the number of A vertices omitting the pair (i,j), and u_i,v_j for its margins. A host spine has a−u_i−v_j+n_ij pages. Requiring between m and K pages is exactly the integer transportation problem with bounds
```
L_ij=(m−a+u_i+v_j)_+,       R_ij=K−a+u_i+v_j.
```
Require L≤R (equivalently K≥m and all R≥0). By lower-bound flow reduction, feasibility is then equivalent to the cuts, for all row sets I and column sets J:
```
U(I)+V(J)−a ≤ Σ_(I×J) R_ij − Σ_(Iᶜ×Jᶜ) L_ij.
```
Indeed subtract L from entries and margins, and apply the ordinary upper-cap cut test. This gives integer attainment whenever the inequalities hold.

**Balance is without loss.** For positive subset sizes i,j, move the first term to the right. The upper-cap part becomes a+ij(K−a)+(j−1)U(I)+(i−1)V(J). It is minimized by choosing the smallest i and j quotas, which also maximizes the opposite rectangle's lower-bound sum. Balancing either margin raises each smallest-quota sum and weakly decreases the top-quota convex sums on the complement. The latter sum, for example with the column subset fixed, is a sum of the largest b−i values of the convex increasing function x↦Σ_(j in Jᶜ)(m−a+x+v_j)_+. This is a symmetric convex function of the margin vector (a maximum over subsets), so averaging two coordinates cannot increase it. The same argument balances the C margin afterward. Empty-set cuts are just the row or column lower-bound sums ≤ their quotas. For the unchanged side, convexity makes these sums decrease when the other side balances; for the changed side every new quota lies between the old extreme quotas and the function ΣL−quota is convex, so its value stays ≤0. Cell nonnegativity also improves as the minimum omission quotas increase. Thus balanced margins retain feasibility of every cut. With these margins, on each rectangle between the two breakpoint sizes b−(a mod b), c−(a mod c), the cut slack is bilinear in i,j. Its minimum is at a corner. Hence it suffices to test sizes from {0,b−(a mod b),b} × {0,c−(a mod c),c}, plus the cell bound and the individual row and column lower-sum checks (the full empty-set cuts). On rectangles abutting zero, the bilinear endpoint calculation uses those empty-set cuts.

**Closed maximum floor, by itself.** Let u=ceil(a/b), v=ceil(a/c), u₀=floor(a/b), v₀=floor(a/c), r_b=a mod b, r_c=a mod c. The sharp largest m is
```
min( a−u−v₀ + floor((u−r_c)/c),
     a−v−u₀ + floor((v−r_b)/b) ).
```
With no upper restriction, only the lower-bound row and column sums matter. A row with quota x uses (c−r_c)t_++r_c(t+1)_+, with t=m−a+x+v₀ integral. This is ≤x iff t≤floor((x−r_c)/c), including x<r_c where the bound is −1. The allowed m is nonincreasing in x, so check the largest quota. The column proof is symmetric.

**Joint separation.** With (a,b,c)=(4,3,3) the sharp cap alone is 2 and the sharp floor alone is 1. For both at once the balanced omission quotas are (1,1,2) on each shore. Cap 2 forces the low–low 2×2 rectangle of n to vanish, so both low rows have to use the last column and both low columns use the last row. The high–high cell is forced zero, giving that spine zero pages. Thus the interval [1,2] is impossible. The omission matrices with rows (1,1,0),(0,0,1),(0,0,1) and (2,0,0),(0,1,0),(0,0,1) attain the separate cap and floor, respectively. Exhaustive lists of the four omission pairs agree. This concerns the common host model, not a solution to #600 or #1033.
