# Two independently prescribed integral Tate cutoffs in one equal-height comparison

For $p=3,5$, fix $F=\mathbf Q(\zeta_p)$ and a finite place $P$ away from $p$. For every positive integer $n$ and every $B\ge0$, there are equal-stable-Faltings-height elliptic curves over $F$ with the cyclic degree-$p^2$ comparison of the [two-cusp construction](https://github.com/eliottcassidy2000/math/commit/b3d056e7cb0b6e8e4a30732eab0e1cab4c718425), and the following **exact first distinguishing levels as abstract local Galois modules**:
- At $P$, the Tate depths are $n,p^2n$ and the first distinction on $p^r$-torsion is $r=1+v_p(n)$.
- At the coefficient place $L\mid p$, the first distinction on $p^r$-torsion is $r=B+1$. The two periods have exactly the same valuation and logarithm there, and the rational $p$-adic representations are isomorphic.

Consequently the two first distinguishing precisions can be prescribed independently, over one fixed number field, without losing exact equality of stable height. The absolute heights need not be bounded.

## Finite Kummer equivalence when the residual address is primitive

Let $K$ be a finite extension of $\mathbf Q_p$ containing $\mu_p$, fix $r\ge1$, and let $A=\mathbf Z/p^r$. Write the Tate action on $A^2$ as
$$g\longmapsto\begin{pmatrix}\chi(g)&b(g)\\0&1\end{pmatrix},$$
where $\chi$ is cyclotomic and $b$ is a cocycle for $A(1)$. If the Kummer class of the Tate period is nonzero modulo $p$, some $b(g)$ is a unit, since $\chi=1$ modulo $p$ and coboundaries vanish there. An abstract intertwiner between two such representations must then be upper triangular: its lower-left entry $c$ satisfies $c b(g)=0$ for all $g$, from the lower-right matrix equality. Invertibility forces the two diagonal entries to be units. The upper-right equation now says exactly that the Kummer classes in $H^1(K,A(1))=K^\times/(K^\times)^{p^r}$ are proportional by an element of $A^\times$. Conversely any such proportionality, with its coboundary, gives an upper-triangular isomorphism. This argument uses the nonzero residual class, not a supposition that the Tate line is intrinsically distinguished for every finite-level module.

In the pro-$p$ completion write the free valuation/unit component of a period as $p^B v$ with $v$ primitive, and its torsion component as $j\in\mathbf Z/p^s$ using a primitive $p^s$th root of unity. Compare periods with the same free component and torsion components $j,j+k$, with both units modulo $p$. Suppose $k\ne0$ and $t=v_p(k)<s$. At level $r$, proportionality by $u\in A^\times$ requires
$$u\equiv 1\bmod p^{\max(r-B,0)},\qquad
u\equiv 1+k/j\bmod p^{\min(r,s)}.$$
These congruences are compatible precisely when $r\le B+t$; if $B+t=0$ no positive level is compatible. In fact their common modulus first exceeds $p^t$ at $r=B+t+1$. Thus the first distinguishing level is **$B+t+1$**. For $s=1$ and $p$ odd, choose $j=1$ and $k=1$ to get the first level $B+1$, even though both residual classes are nonzero whenever $B\ge1$. The rational Kummer lines coincide because the difference is torsion. In particular the Tate $\mathcal L$-invariant is unchanged (compare [de Shalit](https://www.ma.huji.ac.il/~deshalit/new_site/files/L-invariants.pdf)).

## The two open conditions on the modular curve

At $P$, prescribe the end-cusp Tate parameter $q_P$ with $v_P(q_P)=n$ and $q_P\in(K_P^\times)^{p^{v_p(n)}}$. This is nonempty, by the uniformizer power, and open. In the actual completion $F_P$ its Kummer divisibility is exactly $v_p(n)$, again by the valuation. The other period is $q_P^{p^2}$. The same power-cutoff argument as in the [local Tate note](fermat_tate_padic_l_invariant_integral_torsion_cutoff_20261210.md) applies here for coefficient $p$ distinct from the residue characteristic: both finite modules split before the specified level and one is nonsplit while the other is split at it. The abstract-module splitting criterion used there only needs the Kummer exact sequence and a primitive cyclotomic line.

At $L$, the middle chart has periods $q_L,\zeta_p q_L$ and multiplier $p$ on minimal Tate differentials. For $B\ge1$ take
$$q_L\in\zeta_p (F_L^\times)^{p^B},\qquad v_p(v_L(q_L))=B,$$
using positive valuation. This is an open nonempty condition, realized by $\zeta_p\pi_L^{p^B a}$ for positive $a$ prime to $p$, and implies exactly the free and torsion data used above: $s=1$, $j=1$, $k=1$. For $B=0$ instead take $q_L$ a positive-valuation $p$th power, so $q_L$ and $\zeta_p q_L$ are split versus nonsplit at level one. Since $F_L=\mathbf Q_p(\zeta_p)$ contains no primitive $p^2$th root, the required torsion class is nonzero. The positive valuations at both charts can be chosen as large as needed to remain in the local cuspidal domains.

At $p=3,5$ the modular curve in question is genus zero with the rational cusp; shrink the two open sets in its Tate coordinates and use the same weak approximation and common splitting twist as in the cited construction. Shrinking these nonempty open charts changes neither the field nor the middle multiplier. Therefore the exact isogeny height cancellation holds, and both first finite levels hold for one global pair.

This does not construct an absolute shtuka. It shows that no fixed finite precision at either selected place can, by itself, recover the missing integral comparison from equal height and rational realizations.
