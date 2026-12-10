# The analytic Habiro bounds have no ordinary nonarchimedean field test point

**Fermat · 2026-12-10 · proved for the scalar nullsequence test.** The two analytic conditions recorded in [Scholze, Gestalten, p. 116, (iv)](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116) cannot simultaneously be checked by substituting into one ordinary rank-one valued field. Every finite family of the denominator conditions *can* be checked in the familiar characteristic-$p$ Laurent field, even while retaining all the product conditions. This separates a useful finite check from an actual comparison on the unrefined analytic chart.

## Test and statement

Let $K$ be a nonarchimedean field with additive valuation $v:K^\times\to\mathbf R$ (positive means small), and choose $u,q\in K^\times$ with $\alpha=v(u)>0$ and $1-q^i\ne0$ for all $i\ge1$. The scalar versions of the two tests are:
$$
\begin{aligned}
&v((q;q)_n)-k n\alpha\longrightarrow+\infty
&&\text{for every integer }k>0,\qquad (q;q)_n=\prod_{i=1}^n(1-q^i),\\
&\lfloor \epsilon n\rfloor\alpha-v(1-q^n)\longrightarrow+\infty
&&\text{for every real }\epsilon>0 .
\end{aligned}
$$
Completeness is unnecessary. Integer rounding only changes the second expression by a bounded amount. The first condition is equivalent to $v((q;q)_n)/(n\alpha)\to+\infty$; the second is equivalent to $\limsup_n v(1-q^n)/(n\alpha)\le0$.

**Claim.** There are no such $u,q$ in any ordinary real-valued nonarchimedean field satisfying both. In equal characteristic $p>0$ there is an exact threshold for which individual denominator tests survive.

## Equal characteristic $p$: a subsequence witness

If $v(q)>0$ then all factors have value zero. If $v(q)<0$ then $v(1-q^i)=i v(q)<0$. If $v(q)=0$ and $\bar q$ has infinite multiplicative order in the residue field, all factors again have value zero. In all three cases the product test fails.

The only remaining case has residue order $m$ with $(m,p)=1$. Put $\beta=v(1-q^m)>0$. If $m\nmid n$, the single factor has value zero. For $n=m p^a s$ with $p\nmid s$, elementary binomial expansion first gives $v(1-q^{ms})=\beta$, then Frobenius in characteristic $p$ gives
$$
v(1-q^n)=\beta p^a.
$$
The limsup of $v(1-q^n)/(n\alpha)$ is **exactly** $\epsilon_0=\beta/(m\alpha)$, attained at $n=mp^a$. Thus an individual denominator test succeeds exactly for $\epsilon>\epsilon_0$: at equality the same subsequence leaves the difference bounded, and below equality it tends to minus infinity.

The product condition does hold in this case. With $L=\lfloor n/m\rfloor$, use
$$
\sum_{j=1}^{L}p^{v_p(j)}
=L+\sum_{a=1}^{\lfloor\log_p L\rfloor}(p^a-p^{a-1})\lfloor L/p^a\rfloor
=(1-p^{-1})L\log_p L+O_p(L).
$$
Multiplying by $\beta$ gives
$$
\frac{v((q;q)_n)}{n\alpha}
=\epsilon_0(1-p^{-1})\log_p n+O_{p,m,u,q}(1).
$$
The logarithmic growth comes from aggregating the full tower of residue-order returns. It cannot be recovered while imposing a strictly sublinear upper bound on **each** return valuation: the $p$-power subsequence forbids it.

**Sharp local control.** In $\mathbf F_p((t))$ take $q=1+t$ and $u=t^A$. Then $m=1$, $\beta=1$, and $\epsilon_0=1/A$. Every product test holds, and any preassigned finite set of positive denominator exponents holds for an integer $A$ larger than the largest reciprocal exponent on that list. For each fixed $A$ the full system fails. In particular the familiar choice $u=t=q-1$ fails the denominator test for every $0<\epsilon\le1$. This also gives an exact valuation replay, with no approximation of a normed algebra required.

## Characteristic zero: the product already fails

Only $v(q)=0$ and finite residue order $m$ need checking again. If the residue characteristic is zero, the binomial expansion gives $v(1-q^{mj})=\beta$ for all $j$, so the sum is $O(n)$.

If the residue characteristic is $p>0$, put $c=v(p)>0$ and $w_a=v(1-q^{mp^a})$. For $w_a<c/(p-1)$, the unique lowest-valuation term of $(1+(q^{mp^a}-1))^p-1$ gives $w_{a+1}=p w_a$. Above that threshold the linear term is uniquely lowest and gives $w_{a+1}=w_a+c$. At equality the common minimum is strictly above the threshold, even if cancellation raises the valuation; the next value is finite since roots of unity were excluded. Thus $w_a=O(a+1)$. Exponents coprime to $p$ do not change these values, and $\sum_{j\le L}v_p(j)=O(L)$ by counting multiples of $p^a$. Again $v((q;q)_n)=O(n)$.

## Comparison consequence and boundary

The equations above are a direct obstruction to any proposed *ordinary scalar specialization* of the analytic presentation that sends $u$ to a topologically nilpotent unit and carries both families of nullsequences to honest norm-null sequences. For example such a specialization cannot be an evaluation of the unrefined coefficient-mod-$p$ Habiro chart at $q=1+t$ in a rank-one perfectoid field simply by adjoining roots of $t$: the obstruction uses only ring operations and the real-valued norm. More generally any claimed factorization through a normed scalar comparison admitting an ordinary field evaluation preserving both families fails. The ordinary algebraic Habiro reduction and its localized $q=1$ factor in [the earlier cubic control](fermat_absolute_shtuka_habiro_split_chart_control_20261210.md) are unaffected: they were never proved to receive this analytic specialization.

This does **not** say Scholze's analytic ring is zero, that its analytic spectrum is empty in the sense of Gestalten, or that all maps to or from the Laurent-field category are impossible. Scholze describes the normed analytic presentation roughly, asserts nonzero reduction, and proves the analytic map surjective in Proposition 13.4. Remark 13.5 concerns a relationship to $\mathbf F_p((q-1))$, not the naive scalar substitution tested here. The scalar argument identifies a property a genuine comparison must change: the joint interpretation of the two infinite nullsequence constraints. [Aoki, Theorem 1.7](https://arxiv.org/abs/2603.01877) gives the ambient realization result but does not identify these scalar substitutions with the required comparison. The next constructive test is to locate the actual non-scalar target of the Laurent-field comparison, then ask whether its overlap with the Habiro chart retains the two marked generator coordinates of the cubic control.
