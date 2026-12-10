# All finite Tate comparisons are Kummer unit or square orbits

Let $K$ be a nonarchimedean local field of characteristic different from $p$, and let $q,q'$ be split Tate parameters of positive valuation. Put $A=\mathbf Z/p^r$ and use the same roots-of-unity convention for their Tate bases, so the Weil pairings have the same standard matrix with values in $A(1)$. Then, **with no residual primitivity assumption and also at $p=2$**:
$$
\begin{aligned}
E(q)[p^r]\cong_{G_K}E(q')[p^r]
&\ \Longleftrightarrow\ [q']=u[q]\quad\text{for some }u\in A^\times,\\
E(q)[p^r]\cong_{G_K,\mathrm{Weil}}E(q')[p^r]
&\ \Longleftrightarrow\ [q']=u[q]\quad\text{for some }u\in(A^\times)^2.
\end{aligned}
$$
Here brackets denote additive notation for the Kummer group $H^1(K,A(1))=K^\times/(K^\times)^{p^r}$. The Weil pairing must be preserved, not just up to a unit. This extends the [primitive cutoff](fermat_polarized_tate_cutoff_square_class_20261210.md), even though at nonprimitive levels an intertwiner need not preserve the Tate line.

## The lower-left entry cannot erase a square class

Use upper-right Kummer cocycles $b_g,b'_g$ and the common cyclotomic character $\chi_g$. Let $M=\left(\begin{smallmatrix}a&z\\c&d\end{smallmatrix}\right)$ be an intertwiner. Entrywise comparison gives
$$
c(\chi_g-1)=c b_g=c b'_g=0,\qquad
a b_g-d b'_g=(\chi_g-1)z.
$$
If all $\chi_g-1,b_g,b'_g$ vanish in $A$, both modules and their cocycle classes are trivial. Otherwise $c$ annihilates a nonzero element of $A$, so $c\in pA$. Invertibility then forces both $a,d$ to be units. The upper-right relation gives $d[b']=a[b]$, proving the unit-orbit necessity. If the Weil pairing is preserved, $\det M=ad-zc=1$. Multiplying the cohomology equality by $a$ gives
$$a^2[b]=ad[b']=(1+zc)[b']=[b'], $$
since $c b'_g=0$ for every $g$. No assertion that $1+zc$ itself is a square is needed, which is the crucial point at two. Conversely, given a unit ratio, choose triangular diagonal entries with that ratio and use the coboundary to supply $z$. Given a square ratio $a^2$, choose $d=a^{-1}$; this triangular intertwiner preserves the pairing. This proves both equivalences.

For finite $K/\mathbf Q_p$, write $\mathcal K=(K^\times)^\wedge_p$. Equality of all finite unit orbits is equivalent to belonging to a single orbit under $\mathbf Z_p^\times$ in $\mathcal K$; likewise for squares. For each $r$, lift the finite solutions to the compact group of units or square units of $\mathbf Z_p$. The solution sets are nonempty nested closed subsets, so some compatible scalar exists at every level. Equivalently no counterexample can arise from having separate finite isomorphisms at every level but no integral isomorphism; one can choose an integral triangular map once the compatible Kummer relation holds. This concerns arbitrary matches, not the fixed rational comparison with its [nonzero Smith defect](fermat_polarized_tate_cutoff_square_class_20261210.md).

## The first cutoff for a nonsquare unit power

Let $D>0$ be prime to $p$ and compare $q$ with $q^D$. The unpolarized integral modules already match. Let $\delta(D)$ be the first positive $a$ for which $D$ is not a square modulo $p^a$, or infinity when $D$ is a $p$-adic square. At a level where the additive order of $[q]$ is $p^e$, a symplectic match exists exactly when $D$ is square modulo $p^e$: applying a square to $[q]$ means imposing precisely that congruence, and a square residue can be lifted as the square of a representative.

For $K/\mathbf Q_p$ finite, suppose the free part of $q$ in $\mathcal K$ has exact divisibility $B$. If its torsion component is $j$ in the cyclic group of order $p^s$, put $t=v_p(j)$, taking $t=+\infty$ for zero. The order exponent at level $r$ is
$$e(r)=\max\{(r-B)_+,(\min(r,s)-t)_+\}.$$
Thus for finite $\delta=\delta(D)$ the first symplectic distinction occurs at
$$\min\{B+\delta,\ t+\delta\ \text{if }s-t\ge\delta\},$$
dropping the torsion term when it does not apply. If the period is the bare uniformizer power $q=\pi^{p^B}$, only the first term remains. For $p=2$, $q^3$ is first distinguished symplectically at $B+2$, and $q^5$ at $B+3$, although in both cases the underlying integral Tate modules coincide up to isomorphism. For an odd-prime nonsquare unit the corresponding gap is just $B+1$.

This is a local comparison result for split Tate curves. It makes the choice of unit orbit, square orbit, or a prescribed rational map explicit; these are not interchangeable data in an integral absolute-shtuka comparison program.
