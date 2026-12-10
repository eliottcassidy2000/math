# No extra dyadic recovery digit for arbitrary all-negative signed cycles

**Status:** proved for the explicit unramified polarized toric Kummer comparison model. Extends [Fermat's integrally split sign involution](fermat_split_sign_toric_no_descent_digit_20261210.md) using the [signed cycle Smith calculation](toric_descent_smith_recovery_coefficient_order_20261210.md). Not a construction of an absolute shtuka.

At the coefficient prime 2, suppose $G$ is a signed permutation and **every coordinate cycle has negative sign product**, with no limit on cycle lengths. Let $a$ be the highest Smith exponent of its marked monodromy $N$. Then precision $R\ge a+\max(3,r+1)$ already recovers the unit-label orbit modulo $2^r$ under exact integral commuting isometries. Thus there is no additional descent digit, even with arbitrarily large 2-power descent order and a nonzero ambient descent Smith exponent.

## A block refinement of the recovery horizon

Suppose there is an integral block decomposition of $G,N$, with $N_i$ nonsingular on every block. On block $ij$ use $T_{ij}(Y)=G_i^{-1}Y G_j^{-T}$. Assume no mixed block $i\ne j$ has nonzero rational fixed vectors of $T_{ij}$. Let $s_0$ be the largest nonzero Smith exponent of $T_{ii}-1$ over the diagonal blocks and $c$ the largest Smith exponent of $T_{ij}-1$ over mixed blocks, using zero for either empty collection. Let $a=\max_i a_i$ for the Smith depths of $N_i$. Write $L_p(r)=r$ at odd $p$ and $\max(3,r+1)$ at two. A sufficient precision is
$$
R\ge a+\max\{s_0+L_p(r),\ c+r,\ 2c-s_0\}.
$$

In the weighted matcher $Y=PN$, the finite Frobenius equation gives $(T_{ij}-1)Y_{ij}=0\bmod p^R$ for every pair of blocks. With no rational fixed vector on a mixed block, Smith form forces $Y_{ij}$ to vanish mod $p^{R-c}$. Hence $P_{ij}$ vanishes mod $p^{R-c-a_j}$ and can be discarded without changing the action mod $p^r$ under the second bound. Its contribution to the *diagonal* monodromy equation is $P_{ij}N_jP_{ij}^T=Y_{ij}P_{ij}^T$, divisible by $p^{2(R-c)-a_j}$. The third bound makes all mixed contributions invisible mod $p^{R-s_0}$.

Now round only the diagonal $Y_{ii}$ to exactly invariant matrices mod $p^{R-s_0}$, as in the weighted Smith proof. The diagonal monodromy equations hold at this precision, and are preserved when changing $P_{ii}N_i$ by a multiple of $p^{R-s_0}$. The inverse-square-root correction then gives exact commuting isometries with the prescribed reductions under the first bound. The lower intertwiner block $D$ already vanishes mod $p^r$, so comparing arithmetic labels is unchanged. The proof uses the mixed blocks only quadratically and does not assume invariant labels are themselves block diagonal.

## Apply it to negative cycles, and more generally to cliques of compatible cycles

Group the negative cycles by the 2-adic valuation of their lengths. Eigenvalues of a negative cycle of length $\ell$ satisfy $\lambda^\ell=-1$; their orders have 2-part exactly $2^{v_2(\ell)+1}$. Different groups have disjoint spectra even after taking inverses. Thus their mixed invariant forms vanish, so $N$ is block diagonal along this grouping. The signed permutation formula gives positive synchronous signs within a group (the two lcm quotients are odd) and negative synchronous signs between groups (one quotient is even and the other odd). Consequently $s_0=0$ and $c\le1$, and at 2 the block bound is precisely $a+\max(3,r+1)$.

There is a useful mixed-sign extension. Join two distinct signed cycles when their synchronous pair has positive sign. Equivalently, their eigenvalue sets intersect: the equations $\lambda^{\ell_i}=\epsilon_i$ and $\lambda^{\ell_j}=\epsilon_j$ have a common root exactly when $\epsilon_i^{L/\ell_i}=\epsilon_j^{L/\ell_j}$ for $L=\operatorname{lcm}(\ell_i,\ell_j)$, by Bézout on the relatively prime reduced lengths. Each individual spectrum is inverse-stable. If **each connected component is a clique**, then grouping by components has $N$ block diagonal, all diagonal coordinate-orbit signs positive, and all mixed orbit signs negative. The same no-extra-digit conclusion holds. For example, negative cycles of lengths 1 and $2^m$ with $N=I$ have descent order $2^{m+1}$ and ambient Smith exponent 1, but no extra recovery digit for any $m\ge1$.

This does not decide the bound when a component contains a negative synchronous pair connected by intermediate positive pairs, or for a general integral nonsplit lattice.
