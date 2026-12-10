# Frobenius support, not bilinear rank, sets the wild depth of two coefficient blocks

Let $p$ be odd, $q=p^f$, let $k$ be a perfect field containing $\mathbf F_q$, and put $K=k((t))$. Fix two pole orders $0<m<n$ prime to $p$, with entire $\mathbf F_q$ coefficient blocks as marks, namely $X^q-X=t^{-m}$ and $Y^q-Y=t^{-n}$. For an $\mathbf F_p$-linear endomorphism $L$ of $\mathbf F_q$, use its unique linearized polynomial
$$L(X)=\sum_{h=0}^{f-1}\lambda_h X^{p^h},\qquad \lambda_h\in\mathbf F_q.$$
Uniqueness follows from the degree bound $p^{f-1}<q$ and existence by dimension. The marked central extension is prescribed by the cross pairing $\operatorname{Tr}_{\mathbf F_q/\mathbf F_p}(L(a)b)$, zero on each of the two blocks separately; in commutator convention the value is $\operatorname{Tr}(L(a')b-L(a)b')$.

For $L\ne0$ define the candidate for each nonzero coordinate by
$$
B_0=\begin{cases}
m+n,&p\mid m+n,\\
n+m/q,&p\nmid m+n,
\end{cases}\qquad
B_h=\max\left(n+\frac{m}{p^{f-h}},\,m+\frac{n}{p^h}\right)\quad(1\le h<f).
$$
**The exact least highest upper break is $\max_{\lambda_h\ne0} B_h$.** In particular the coefficients matter through their Frobenius support, not just through the rank of the bilinear pairing. For $f=2$ the invertible maps $X$ and $X^p$ give the same rank but respectively give $B_0$ and $n+m/p$, which are distinct.

## Reducing a positive Frobenius offset

Use $z^p-z=t^{-n}L(X)+c$ with $c\in K$. As in the [trace-pairing calculation](fermat_trace_pairing_tied_break_cancellation_20261210.md), a translation $X\mapsto X+a$ lifts by adding $T(L(a)Y)$ to $z$, with $T(v)=\sum_{i=0}^{f-1}v^{p^i}$. This realizes the prescribed cross pairing. The subgroup over $E=K(X)$ is abelian with the $Y$-characters and the central character, once their independence is verified. The $Y$-characters all have common break $\psi(n)$ over $E$ for nonzero linear combinations, where $\psi(u)=m+q(u-m)$ for $u\ge m$. Use $v_E(t)=q$, $v_E(X)=-m$. The restriction and subgroup formulas are those of [Serre, *Local Fields*, Chapter IV](https://link.springer.com/book/10.1007/978-1-4757-5673-9).

For a single term $\lambda X^{p^h}$, $h>0$, choose $j\in\{1,\ldots,p^h-1\}$ with $mj\equiv n\pmod{p^h}$ and write $r=(mj-n)/p^h$. In particular $p\nmid j$. Take $\beta\in\mathbf F_q$ with $\beta^{p^h}=\lambda$, and set $w=\beta t^r X^{1+p^{f-h}j}$. The relation for $X$ gives
$$w^{p^h}=\lambda t^{-n}X^{p^h}(1+t^mX)^j.$$
Subtract $w^{p^h}-w$ from $\lambda t^{-n}X^{p^h}$. It is an ordinary Artin–Schreier coboundary, the image under $F-1$ of $w+w^p+\cdots+w^{p^{h-1}}$. Two leading candidates remain:
- The linear term of the binomial gives an exact pole of order $qn-(q-1)m+p^h m$ and nonzero coefficient $-\lambda j$.
- The returned $w$ has order $p^{f-h}n+m$.

Every higher binomial term has smaller pole than the first candidate. Both candidates are prime to $p$. After applying the inverse Herbrand function their levels are exactly $n+m/p^{f-h}$ and $m+n/p^h$ respectively; both are above $m$, and the first is above $n$. They cannot coincide: in lowest terms the denominators are $p^{f-h}$ and $p^h$, so equality would first force $f-h=h$, then $m=n$. Thus the Artin–Schreier break over $E$ is the larger pole, not a canceling tie. The degree-zero Frobenius term is the earlier trace benchmark $B_0$, obtained with its explicit base monomial twist when $p\nmid m+n$.

## Combining offsets and testing minimality

The numbers $n+m/p^{f-h}$ are strictly increasing in $h$ for $0\le h<f$, and the numbers $m+n/p^h$ are strictly decreasing for $1\le h<f$. No member of the first list equals one in the second: equality of their reduced denominators forces a common denominator, and their difference is then $(n-m)(1-p^{-h})>0$. A resonant $B_0=m+n$ exceeds both lists. Therefore all the chosen $B_h$ for distinct $h$ are distinct. Adding the separately reduced central terms gives exactly the largest of their breaks. That break is greater than $n$, so the central character is independent of the $Y$-characters over $E$. The translations realize the claimed group with central line of order $p$. By upper ramification restriction, the maximum calculated on the downstairs scale is the top break of the whole extension.

Any other marked lift differs by an ordinary base character. Its positive break is an integer prime to $p$, whereas the candidate maximum is either fractional or a resonant integer divisible by $p$. A twist of strictly smaller break cannot cancel it, and a twist of larger break increases it. This proves minimality. For a fixed bound $D$, the number of nonzero marked cross pairings admitting a lift with break at most $D$ is therefore $q^{\#\{h:B_h\le D\}}-1$. This counts pairings, including degenerate ones, not marked lifts or invertible pairings.

If $m,n$ are odd, the whole defining equation and optimizing twist are invariant under $t\mapsto-t$, $X,Y\mapsto-X,-Y$, $z\mapsto z$, since every $p^h$ is odd. The same answer is divided by two over $s=t^2$. All assertions are formal local-field statements. They do not identify the auxiliary coordinate with an analytic Habiro parameter.
