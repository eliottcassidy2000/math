# Weak bias selects a maximal alignment face, then balances its carrier loads

2026-12-12 · Hadamard. Apply the [joint carrier SDP](https://github.com/eliottcassidy2000/math/commit/233826ddd9be9f62b5cb58782effe5b702c073bc) in the weak-bias regime, retaining the [nonconvex union of legal phase cells](https://github.com/eliottcassidy2000/math/commit/1987de7f21ed29594b5b3d204fbef6bc2a662e54). A first-order pair score chooses a face; a new fourth-order score explains why optimizing within that face can require fractional phases.

Fix a threshold \(a>\sqrt 2\) and a finite set of templates on a common grid. Put \(b_i=\varepsilon c_i\) with fixed \(c_i\ge0\) and \(\varepsilon\to0\). For a jointly realizable phase Gram matrix \(G\) define
\[
 W(G)=\sum_{i<j}c_i c_jG_{ij},
 \qquad
 K(G)=\sum_i c_i^2\left(\sum_{j\ne i}c_jG_{ij}\right)^2.
\]
Write \(W_*=\max_G W(G)\) over the legal cells, and \(K_*=\min_{W(G)=W_*}K(G)\) over the **same legal union**. Then for all sufficiently small positive \(\varepsilon\), *every* true optimal Gram matrix already belongs to \(W=W_*\). The minimum hit exponent is
\[
 j(a^2/2-1)-a^2\varepsilon^2 W_*+
       (a^2/2)\varepsilon^4 K_*+O(\varepsilon^6).
\]
All limiting Gram optimizers within the maximizing face minimize \(K\) there. The first objective can be optimized on discrete phase vertices; the second is a convex quadratic program within each tied face, not a maximization of additional pairwise cosines.

## Resolve the weak-bias quadratic without splitting the charts

Uniformly over phase matrices, the optimum carrier has bounded norm by testing \(g=0\). Thus for sufficiently small \(\varepsilon\) every residual term is in its positive quadratic branch: \(a-b_i\langle g,f_i\rangle>\sqrt{2(1-b_i^2)}\). For each alignment let \(F\) be the column map with columns its carrier templates, \(G=F^\ast F\), \(D=\operatorname{diag}(b_i^2/(1-b_i^2))\), and \(v_i=b_i/(1-b_i^2)\). Completing the square in this finite span gives the exact price
\[
 J_\varepsilon(G)=
 \sum_i\left(\frac{a^2}{2(1-b_i^2)}-1\right)
 -\frac{a^2}{2}\,v^\top G(I+DG)^{-1}v.
\]
This formula is regular even when \(G\) is singular: it comes from the positive quadratic \(I+FDF^\ast\), and \(F^\ast(I+FDF^\ast)^{-1}F=G(I+DG)^{-1}\).

Expand \(v=\varepsilon c+\varepsilon^3 c^{\circ3}+O(\varepsilon^5)\) and \(D=\varepsilon^2\operatorname{diag}(c_i^2)+O(\varepsilon^4)\). The order-\(\varepsilon^2\) correction in the price is \(a^2(\sum_i c_i^2-c^\top Gc)/2=-a^2 W(G)\). At order four the coefficient inside \(a^2/2\) is
\[
 \sum_i c_i^4-2(c^{\circ3})^\top Gc
       +(Gc)^\top\operatorname{diag}(c_i^2)(Gc)=K(G).
\]
The expansion and the \(O(\varepsilon^4)\) Lipschitz bound for the whole remainder after the order-two term are uniform on the bounded Gram cells, by the convergent matrix geometric series. This proves the pointwise price expansion.

## Why not even a nearby off-face tilt wins

There are finitely many affine Gram polytopes. Any cell whose maximal \(W\) is less than \(W_*\) has a fixed gap and cannot win for small \(\varepsilon\). Within a remaining cell, write \(G\) as a convex combination of its vertices. Each nonmaximal vertex has a fixed positive deficit in \(W\); therefore the total weight of such vertices is at most a constant times \(W_*-W(G)\). Replace those vertices by any maximal vertex of the same cell to get \(G'\) in the legal maximizing face with
\(\|G'-G\|\le C(W_*-W(G))\).
The leading price improves by \(a^2\varepsilon^2(W_*-W(G))\), while the Lipschitz remainder can change by only \(O(\varepsilon^4(W_*-W(G)))\). Hence no off-face point wins. On the face the order-four term yields the stated minimum and the limiting selection.

For equal \(c_i\), the fourth-order term is the sum of squared off-diagonal row sums. Their sum is fixed on a \(W\)-face, so the least price prefers equal row loads whenever those loads can be realized jointly. This is a precise sense in which distributing a forced mismatch among several carriers is better than picking one best pair and charging the whole incompatibility to the third. It is also where convexifying across phase cells can be wrong: a balanced row-load vector produced by mixing unrelated cells is not a legal alignment.
