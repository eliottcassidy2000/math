# Exact least wild break for a monomial Heisenberg lift

Let $k$ be a perfect field of characteristic $p$, $K=k((t))$, and choose $0<m<n$ with $p\nmid mn$. Fix the **marked** Artin–Schreier characters $a=t^{-m}$ and $b=t^{-n}$. Among all $U_3(\mathbf F_p)$ lifts of these two characters, the minimum possible highest upper-numbering ramification break over $K$ is
$$
\boxed{\quad
\begin{cases}
m+n,&p\mid m+n,\\
n+m/p,&p\nmid m+n.
\end{cases}
\quad}
$$
There is a single central monomial twist that attains the second value. Thus an exact bound on the generating marks can miss a forced fractional break.

## The upper break from a cyclic intermediate field

Choose $x,y,z$ with
$$x^p-x=t^{-m},\qquad y^p-y=t^{-n},\qquad z^p-z=t^{-n}x+c,\quad c\in K.$$
This is the usual marked Heisenberg lift: $(x,y,z)\mapsto(x+i,y+j,z+i y+h)$ preserves the equations, with $i,j,h\in\mathbf F_p$. For $c=0$, the two defining characters over $E=K(x)$ have distinct positive breaks by the pole computation below, which proves the full degree $p^3$ and realizes all these automorphisms. Every other marked lift is a central character twist of this one: two homomorphisms with the same two quotient coordinates differ by a character into the central $\mathbf F_p$. Artin–Schreier gives that character by adding a $c$ to the last equation (equivalently, replace $z$ by $z+w$ for $w^p-w=c$). In particular all such lifts are onto, since the two horizontal characters are independent and their commutator fills the center.

Normalize $v_E(t)=p$, so $v_E(x)=-m$. The cyclic degree-$p$ extension $E/K$ has break $m$ and inverse Herbrand function $\psi(u)=m+p(u-m)$ for $u\ge m$. We use upper-numbering compatibility for quotients and restriction to subgroups (see [Serre, *Local Fields*, Chapter IV](https://link.springer.com/book/10.1007/978-1-4757-5673-9)). In particular a downstairs character of break $\ell>m$ restricts to one of break $\psi(\ell)$, and a character of break at most $m$ restricts to one of break at most $m$. For $\ell>m$ this follows directly from $G_K^u\subseteq G_E$ for $u>m$ and $G_E^{\psi(u)}=G_E\cap G_K^u$. Over a perfect residue field an Artin–Schreier class with a leading pole of order prime to $p$ has exactly that break; reduction subtracts $p$th-power coboundaries, so any nonzero break is an integer prime to $p$.

The break of $y$ over $E$ is $\psi(n)=pn-(p-1)m$. For $c=0$, the leading pole of $t^{-n}x$ has order $pn+m$, prime to $p$, so the last character has this break, larger than that of $y$. At any twist, the highest upper break of the group over $E$ is the maximum of these two character breaks, because the subgroup fixing $x$ is elementary abelian of rank two. Above $m$ on the downstairs scale this subgroup contains all the ramification groups, so the highest break over $K$ is the inverse $\psi^{-1}$ of that maximum.

## The resonant and nonresonant cases

Put $l=m+n$. If $p\mid l$, no base character can restrict to break $\psi(l)=pn+m$: all downstairs positive Artin–Schreier breaks are prime to $p$. Adding any restricted class of a different break cannot cancel the top term, since in a filtered group a sum of classes of different exact levels has the maximum level. Hence $c=0$ is already optimal and its break over $K$ is $l$.

If $p\nmid l$, choose $j\in\{1,\ldots,p-1\}$ with $mj\equiv l\pmod p$, and $r=(mj-l)/p$. In fact $j\ne1$ since $p\nmid n$, and this case cannot arise for $p=2$. Let $\alpha=j^{-1}\in\mathbf F_p$ and twist by $c_*=\alpha t^{-l}$. The element $w=\alpha t^r x^j$ satisfies
$$w^p=\alpha t^{-l}(1+t^m x)^j,\qquad v_E(w)=-l.$$
Subtracting $w^p-w$ from $t^{-n}x+c_*$ cancels the term linear in $x$. The leading surviving pole comes from the quadratic term: its coefficient $-\alpha\binom j2$ is nonzero, and its order
$$\gamma_2=pl-2(p-1)m=pn-(p-2)m$$
is prime to $p$ and exceeds $l$ since $n>m$. Higher terms in the binomial have strictly smaller order. Thus the twisted last character has break exactly $\gamma_2$, which exceeds $\psi(n)$ by $m$. The upper break over $K$ is $\psi^{-1}(\gamma_2)=n+m/p$. No second twist can lower this: it would need to restrict to an $E$-character of break exactly $\gamma_2$, but $\psi^{-1}(\gamma_2)$ is not an integer. This proves the minimum.

## Quadratic tame descent

If $p$ is odd and $m,n$ are both odd, the preceding minimizing lifts also descend across $s=t^2$ as $U_3(\mathbf F_p)\rtimes C_2$ over $k((s))$. Lift $t\mapsto-t$ by $x\mapsto-x$, $y\mapsto-y$, $z\mapsto z$. The inhomogeneous term $t^{-n}x$ stays fixed, as does $c_*$ (its exponent $m+n$ is even), or $c=0$ in the resonant case. The highest positive break over $k((s))$ is half the corresponding break over $K$, by the tame Herbrand function. Any mixed lift must restrict to one of the marked lifts considered above, so this is the minimum among mixed lifts too. For example, the pair $(m,n)=(1,3)$ at $p>3$ has minimum $(3+1/p)/2$ downstairs; the pair $(1,5)$ at $p=3$ has minimum $3$ downstairs.

This extends the [relative tame pole budget](fermat_formal_tame_frattini_lifting_and_pole_budget_20261210.md) to the deepest break for these fixed monomial marks at length one. It does not assert a formula for arbitrary linear combinations of poles, higher Witt lengths, or an analytic Habiro puncture.
