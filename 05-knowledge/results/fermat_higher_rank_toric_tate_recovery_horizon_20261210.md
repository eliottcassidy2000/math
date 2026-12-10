# Recovering a higher-rank toric Tate unit form from one finite comparison

Let $K$ be a nonarchimedean local field with finite residue field of size $Q$ and residue characteristic different from the coefficient prime $p$. Consider split totally toric polarized Tate models of rank $g$, in dual bases for their torus and period lattice. The required input is a symmetric multiplicative period matrix with nonsingular symmetric valuation matrix $N\in M_g(\mathbf Z_p)$; equivalently, use the symplectic Kummer representations defined below. This is the torus/period-lattice part of [Mumford's split degenerating-abelian-variety construction](https://www.numdam.org/item/?id=CM_1972__24_3_239_0). No existence assertion for arbitrary global periods is needed.

In compatible $p^R$-root coordinates the Galois action is
$$
\rho(\gamma)=\begin{pmatrix}\chi_\gamma I_g&C_\gamma\\0&I_g\end{pmatrix},
\qquad C_\gamma=C_\gamma^T,
$$
where the entries of $C$ are Kummer cocycles of the corresponding periods. The compatible symplectic form has values in the cyclotomic twist. By taking symmetric representatives, the two marked Kummer coordinates are the valuation matrix $N$ and the unit matrix $U$, the latter with entries in $\mathbf Z/p^b$, $b=v_p(Q-1)$, after choosing a generator of the pro-$p$ residue-unit group. Indeed principal units are uniquely $p$-divisible, and the pro-$p$ completion of $K^\times$ is valuation $\mathbf Z_p$ plus this cyclic residue factor. On a tame inertia generator the matrix cocycle is $N$ by the compatible-root formula. All conclusions below refer to the specified split models, not a general semistable uniformization with an abelian part.

## 1. At sufficient finite depth, abstract polarized matching is congruence of Kummer matrices

Let $a$ be the highest Smith exponent of $N$ (so $p^aN^{-1}$ is integral). Suppose two such models match symplectically modulo $p^R$, with $R>a$. Write an intertwiner in blocks as $M=\left(\begin{smallmatrix}A&B\\D&E\end{smallmatrix}\right)$. Intertwining a tame generator gives $DN=0\bmod p^R$. Smith form then makes $D$ divisible by $p$, so $A$ is invertible mod $p^R$. For all Galois elements the same equations give $C'_\gamma D=0$ and
$$A C_\gamma-C'_\gamma E=(\chi_\gamma-1)B.$$
The symplectic relation gives $EA^T-DB^T=I$. Multiplying the cohomology equation on the right by $A^T$ now proves
$$ [C']=A[C]A^T.$$
The correction term involving $D$ vanishes by the Galois equations, whether or not $M$ itself is upper triangular.

Conversely a matrix $A$ giving this cohomological congruence lifts to an upper triangular symplectic intertwiner. Set $E=A^{-T}$ and choose the upper-right coboundary after multiplying the equation by $A^{-1}$. The resulting matrix of cocycle differences is symmetric, so representatives for the coboundary can be chosen symmetrically, entry by entry on and above the diagonal. This imposes $A^{-1}B=(A^{-1}B)^T$, exactly the remaining symplectic condition. In particular the unit and valuation congruences must use the **same** matrix $A$, not separately selected changes of basis.

## 2. Normalizing the monodromy matrix exactly

Assume the two periods have the same marked $N$. For odd $p$ a finite polarized match modulo $p^R$ with $R\ge a+r$ determines the orbit of the unit form modulo $p^{\min(r,b)}$ under the **integral** isometry group
$$O(N,\mathbf Z_p)=\{A_0\in\mathrm{GL}_g(\mathbf Z_p):A_0 N A_0^T=N\},\quad r\ge1.$$

Lift the finite $A$ to an integral invertible matrix, and set $M_0=A N A^T$, $T=M_0N^{-1}$. The finite valuation congruence gives $T=I+O(p^{R-a})$. Since $TN=NT^T$, the same adjoint identity holds for its binomial-series inverse square root $S=T^{-1/2}$. For odd $p$, that series is integral and $S\equiv I\bmod p^{R-a}$; its coefficients are the signed central binomial coefficients divided by powers of four. As $S$ commutes with $T$,
$$ S M_0 S^T=S T S N=N.$$
Hence $A_0=SA$ is an exact integral isometry of $N$ and is still congruent to $A\bmod p^r$. The unit congruence from the finite match therefore holds using $A_0$.

At $p=2$ the same proof gives the sufficient bound $R\ge a+\max(3,r+1)$. If $T-I$ is divisible by $2^k$, $k\ge3$, the series converges with $S-I$ divisible by $2^{k-1}$: its coefficient in degree $j\ge1$ has valuation at least $1-2j$. The required loss of at most one extra digit is a bound for this construction, not asserted sharp for every $N$.

Consequently, when $b>0$, a single sufficiently deep match (odd $p$: $R\ge a+b$; at two: $R\ge a+\max(3,b+1)$) already determines whether the full unit forms are in the same integral $O(N)$-orbit. If yes, the two full integral polarized Kummer representations are isomorphic by the triangular construction applied integrally, since their valuation and full unit coordinates then agree under the same exact $A_0$. If $b=0$ there is no unit coordinate at all. In rank one $O(N)=\{\pm1\}$ acts trivially on the unit form, recovering the earlier [fixed-depth recovery principle](fermat_tate_fixed_depth_orbit_census_and_gauge_horizon_20261210.md). In higher rank the orthogonal orbit is a genuine residual ambiguity.

This gives a finite integral diagnostic for split toric comparisons: above the last Smith depth, finite matchers must preserve the correct coupled valuation/unit congruence, and above the recovery horizon an exact monodromy isometry can replace the finite approximate one. It neither identifies a Habiro scalar chart nor asserts reconstruction for arbitrary absolute shtukas.
