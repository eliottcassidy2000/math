# The polarized finite matching trees at the two Tate cusps

Use the $p=5$ equal-height splice from the [square-class cutoff](fermat_polarized_tate_cutoff_square_class_20261210.md), over $\mathbf Q(\zeta_5)$. At the degeneration place $P$, let the first distinction be $A+1$ with the periods $q_P,q_P^{p^2}$. At the coefficient place $L$, let it be $B+1$ with positive $B$, torsion coordinates $2,3$, and a shared free Kummer part of exact divisibility $B$. This note counts and compares the reductions of **actual Weil-preserving isomorphisms** before the two prescribed cutoffs. It counts maps, not conjugacy classes. Several of the local formulas hold for any odd $p$ under the same hypotheses.

## 1. Coefficient place: two residual choices, then a regular tree

More generally let $K=\mathbf Q_p(\zeta_p)$ with $p$ odd. Choose $j,k\bmod p$ so that $j,j+k$ are units and $(j+k)/j$ is a square, with $k\ne0$. Take periods whose Kummer classes have these torsion coordinates and the same free part of exact divisibility $B\ge1$. For $1\le r\le B$, compatible Tate splittings of the common free part give the two upper-right entries $j\eta(g)$ and $(j+k)\eta(g)$ modulo $p^r$, where
$$\eta(g)=(\chi(g)-1)/p\in\mathbf Z_p.$$
This follows by choosing the cyclotomic roots for a primitive $\zeta_p$; the free part is zero at those levels. Some $\eta(g)$ is a unit because the cyclotomic image over $K$ is $1+p\mathbf Z_p$.

Every symplectic intertwiner is upper triangular because the residual Kummer marks are nonzero. Write it as $\left(\begin{smallmatrix}a&z\\0&a^{-1}\end{smallmatrix}\right)$ over $\mathbf Z/p^r$. The exact condition is
$$j a-(j+k)a^{-1}=p z \pmod{p^r}.$$
In particular the residue of $a$ is one of the two square roots of $(j+k)/j$. Each lift of either root to a unit mod $p^r$ determines $z$ mod $p^{r-1}$ and leaves $p$ choices mod $p^r$. Hence the number of maps at precision $r$ is **$2p^r$**. At level one each sign has $p$ choices for $z$. Every map at level $r<B$ has exactly $p$ lifts to precision $r+1$: replacing a chosen lift of $a$ by $a+p^r h$ changes the divided expression $(j a-(j+k)a^{-1})/p$ in the last required digit by $p^{r-1}h(2j\bmod p)$. There is exactly one $h$ making it reduce to the prescribed $z$, and then the top digit of the new $z$ is free. At $B+1$ there are no maps by the polarized cutoff theorem. Thus no branch dies early.

## 2. Degeneration place: Frobenius can prune early

At $P$, through precision $A=v_p(v_P(q_P))$, the two modules have compatible split Tate bases. Their inertia is trivial at those levels, and Frobenius acts by $\operatorname{diag}(Q,1)$ for residue cardinality $Q$. Put $b=v_p(Q-1)$. At level $r\le A$ the symplectic maps are exactly the matrices of determinant one whose off-diagonal entries are annihilated by $Q-1$. Their number is
$$
\begin{cases}
p^{3r-2}(p^2-1),& r\le b,\\
(p^r-p^{r-1})p^{2b},&r>b.
\end{cases}
$$
For $r\le b$ this is the whole $\mathrm{SL}_2(\mathbf Z/p^r)$, counted by reduction from $\mathbf F_p$. For $r>b$ the off-diagonal entries lie in $p^{r-b}$, the first diagonal must be a unit, and the determinant condition sets the second diagonal uniquely.

For $1\le r<R\le A$, a level-$r$ map lifts to level $R$ exactly when **each off-diagonal entry is divisible by $p^{\max(0,R-b)}$ modulo $p^r$**, interpreted as zero if that exponent is at least $r$. Necessity is the Frobenius commutation condition upstairs. If $R\le b$, sufficiency is smooth lifting in $\mathrm{SL}_2$ (or lift a primitive first column and solve for the second). If $R>b$, choose lifts of the off-diagonals with the required divisibility; the first diagonal must be a unit and can be lifted, then the determinant condition determines the other. Even if $r\le b$ the claimed divisibility forces that first diagonal to be a unit whenever $R>b$. At $A+1$ the inertia distinction leaves no maps.

For instance if $b\ge1$ and $r=b<A$, exactly the maps diagonal modulo $p$ survive to $b+1$, a fraction $1/(p(p+1))$. If $b<r<A$ and $b\ge1$, exactly a fraction $p^{-2}$ survive to the next level; if $b=0$, every map survives until the cutoff. The coefficient-place tree has no such early pruning.

## Meaning of the comparison

Two places can have the same first failing precision while having quite different sets and transition laws of successful identifications before it. The degeneration side reflects the inertia thickness and the Frobenius eigenvalue gap; the coefficient side reflects the cyclotomic affine equation and its two square-root choices. Neither collection makes the [designated rational isometry](fermat_polarized_tate_cutoff_square_class_20261210.md) integral: that has Smith exponents $(-1,1)$ throughout this family. These are explicit local comparison diagnostics using the equal-height Tate splice, not a construction of an absolute shtuka.
