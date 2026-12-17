# The leading different unit reads the wild Frobenius multiplier coset

This extends [Euler's signed quintic different test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/213bea1a7fff95d7b03c8711111efa6e3ecd4233/research/chebotarev-a5-wild-bit-via-quintic-different-unit.md) and complements [Pythagoras's first-layer norm clock](https://github.com/eliottcassidy2000/absolute-shtuka/blob/73483642a527b85c50f5f37b8c7fe45c2150a759/research/wild-prime-degree-one-jet-unramified-norm-clock.md). The latter treats different exponent $2p-2$; here the tame inertia can be nontrivial and no exponent is prescribed. This is an elementary extraction rule for a standard local-field classification, not a claim that prime-degree local Galois groups were unclassified; see, for example, [Awtrey et al.](https://www.m-hikari.com/ija/ija-2019/ija-5-8-2019/p/awtreyIJA5-8-2019.pdf) for a classification by Eisenstein representatives over an unramified quadratic base.

Let $E/K$ be a totally ramified separable extension of odd prime degree $p$ of local fields with finite residue field $k$ of characteristic $p$. Write $q=|k|$, $M$ for the normal closure, and $\pi$ for any uniformizer of $E$ with monic Eisenstein polynomial $F$. Set
$$
d=v_E(F'(\pi)),\quad u=\overline{F'(\pi)/\pi^d}\in k^\times,\quad
m=\frac{p-1}{\gcd(p-1,d)},\quad \eta=\operatorname{Norm}_{k/\mathbf F_p}(-u).
$$
Then the tame inertia order in the normal closure is $m$. With the arithmetic Frobenius convention $x\mapsto x^q$, its conjugation multiplier on the wild $C_p$, as a coset modulo tame inertia, is exactly
$$
[\eta]\in \mathbf F_p^\times/\mu_m .
$$
In particular if $f$ is the order of that coset, $[k_M:k]=f$, and the decomposition and inertia groups have orders $pmf$ and $pm$. The output is a marked coset, not just the order and not a choice of lift inside that coset. One can recover an individual multiplier when $m=1$.

## Proof

Let $D=\operatorname{Gal}(M/K)$, $H=\operatorname{Gal}(M/E)$, $I$ be inertia, and $P$ be wild inertia. The faithful action on the $p$ embeddings puts $D$ inside $S_p$; total ramification of $E/K$ implies $p\mid |I|$, and the $p$-part of $p!$ is $p$. Thus $P=C_p$ is normal and regular on the embeddings. In the normalizer of a regular $p$-cycle, $D=P\rtimes H$, and the multiplier homomorphism on $H$ embeds it in $\mathbf F_p^\times$. Write $m_0=|I\cap H|$, so $v_M(\pi)=m_0$, and $f_0=|H|/m_0$. The multiplier image of $I\cap H$ is $\mu_{m_0}$.

For a generator $\sigma$ of $P$, put $\Delta=\sigma\pi-\pi$ and $r=v_M(\Delta)$. Wild inertia acts trivially on each graded piece of the valuation filtration, so by telescoping every $\sigma^i\pi-\pi$ has leading term $i\Delta$ for $1\le i<p$. Hence $m_0d=(p-1)r$. If $\tau\in I\cap H$, its action on the one-dimensional $r$-th graded piece multiplies by $\chi(\tau)^r$, where the tame character $\chi$ is faithful on $I\cap H$. On the other hand $\tau$ fixes $\pi$ and conjugates $\sigma$ to $\sigma^{a(\tau)}$, so the multiplier on that same line is $a(\tau)$. This too is faithful, forcing $\gcd(r,m_0)=1$. The reduced denominator of $d/(p-1)=r/m_0$ is therefore $m_0=m$.

Let $b\in k_M^\times$ be the residue of $\Delta^m/\pi^r$. Let $\tau\in H$ act as arithmetic Frobenius on $k_M$, and write $a=a(\tau)$. The same leading-term argument now gives $b^q=a^m b$. By Wilson's formula, multiplying the $p-1$ leading differences gives
$$
-u=b^{(p-1)/m}.
$$
Consequently $\eta^m=(-u)^{m(q-1)/(p-1)}=b^{q-1}=a^m$. The group $\mathbf F_p^\times$ has exactly $\mu_m$ as the kernel of exponent $m$, proving the coset identity. The coset of the arithmetic Frobenius in $H/(H\cap I)$ has order $f_0$, so the two quantities computed in $E$ indeed give $(m_0,f_0)$. In particular the result is independent of the uniformizer although the raw derivative residue need not be.

## Short coefficient extraction and distinct checks

Write $F(X)=\sum_{j=0}^p c_jX^j$ with $c_p=1$, and choose a base uniformizer $\varpi$. The nonzero derivative terms have distinct valuations $p\,v_K(jc_j)+j-1$ mod $p$, so there is a unique minimizer $j$. For $v=v_K(jc_j)$, the leading unit is
$$
u=\overline{(jc_j)/\varpi^v}\,(-\overline{c_0/\varpi})^{-v}.
$$
Thus arbitrary mixed-characteristic base ramification adds no second residue read. This also works in equal characteristic, simply omitting zero derivative terms.

Over $\mathbf Q_5$, the two Eisenstein quintics $X^5+5X^2+5$ and $X^5+10X^2+5$ both give $d=6$ and $m=2$; the first has $\eta=2$, of order two modulo $\{1,-1\}$, while the second has $\eta=4$, trivial in that quotient. Hence the closures have orders 20 and 10 with the same inertia order 10. The first example is outside the local $A_5$ slice and demonstrates why the different-unit **sign alone** is not the general read. In the $A_5$ slice with $4\mid d$ one has $m=1$, and Euler's two values $u=-1,+1$ reproduce $f=1,2$.

This calculation reads a marked tame quotient from the original field without constructing the normal closure. It changes neither the abelian Chebotarev input nor the status of the proposed global descent.
