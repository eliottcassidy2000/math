# Erdős #25: hybrid short guards and multiresidue prime sieving

**Proved restricted logarithmic criterion.** A first-owner quotient can be tested against a periodic guard *and* any collection of prime-period exclusions coprime to that guard. An explicit truncated sieve sum controls the whole range before a full mixed period is visible. The price of the prime sieve is set by its weighted divisor distribution, not its full period. This does not settle [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## 1. Row data and statement

Normalize \(0\le a_m<m\). A true first-owner hit \(n=a_m+mk\) at modulus \(m\) has \(k\ge1\) and avoids all earlier translated quotient bans (see [Chojecki, Prop. 4.2](https://www.ulam.ai/research/erdos25.pdf)). An earlier compatible rule \(j\) excludes one residue modulo \(j/\gcd(j,m)\). Select any periodic guard containing the true quotient survivors, of period \(q_m\) with \(S_m\subset[1,q_m]\) representing allowed residues. Write
\[
 w_m=|S_m|/q_m,\qquad \ell_m=\sum_{r\in S_m}1/r.
\]
Also select any finite collection of primes \(p\nmid q_m\) for which \(0<\nu_m(p)<p\) residues are demonstrably forbidden by earlier rules. Multiple residues per prime are allowed. A row already forbidden everywhere can simply be dropped. For squarefree \(d\) supported on those primes set \(h_m(d)=\prod_{p\mid d}\nu_m(p)/(p-\nu_m(p))\), and let
\[
 G_m(z)=\sum_{\substack{d\le z,\ d\ \mathrm{squarefree}\\p\mid d\Rightarrow p\text{ selected}}}h_m(d),\qquad
 J_m(z)=4+8\int_1^z\frac{dv}{vG_m(v)}.
\]
Here \(d=1\) is always included. For choices \(z_m\ge1\), a sufficient criterion is
\[
 \sum_m\frac{w_m}{m G_m(z_m)}<\infty,\qquad
 \sum_{m\le X}\frac{\ell_m+w_mJ_m(z_m)}{m}=o(\log X). \tag{1}
\]
Under (1), the activated union has logarithmic density equal to its unactivated Haar measure \(\beta\), and its survivor has \(1-\beta\). The two prices can instead be capped at the better estimate available for each individual row.

## 2. Count before the period: no density approximation

Suppress \(m\). For each \(r\in S\), substitute \(k=r+qb\). Each prime test still forbids exactly \(\nu(p)\) values of \(b\bmod p\), as \(p\nmid q\). Count the positive \(b\le Y\) that avoid every selected prime's banned residues. For squarefree products use \(g(d)=\prod_{p\mid d}\nu(p)/p\) and \(\nu(d)=\prod_{p\mid d}\nu(p)\). Simultaneously falling in the banned sets for \(d\) means belonging to \(\nu(d)\) CRT classes modulo \(d\); the count is \(Yg(d)+O(\nu(d))\), with constant at most one.

With the standard [Selberg quadratic majorant](https://ford126.web.illinois.edu/sieve2023.pdf#page=43), take real weights \(\lambda_d\) supported on the selected squarefree divisors \(d\le z\), with \(\lambda_1=1\). On a survivor the sum of weights for tests met equals one, so its square is a pointwise upper bound. The quadratic main term diagonalizes as
\[
 \sum_{d,e}\lambda_d\lambda_e\,g([d,e])
 =\sum_r \frac1{h(r)}
       \left(\sum_{d:r\mid d}\lambda_d g(d)\right)^2.
\]
Choose the inner coordinate to be \(\mu(r)h(r)/G(z)\) for \(r\le z\) on the selected support and zero otherwise. Möbius inversion gives \(\lambda_1=1\), main term \(1/G(z)\), and
\[
 |\lambda_d|=\frac{h(d)}{g(d)G(z)}
        \sum_{\substack{e\le z/d,\ (d,e)=1\\e\text{ supported squarefree}}}h(e)\le 1.
\]
The inequality follows because multiplying these \(e\) by every divisor of \(d\) produces distinct terms of \(G(z)\), and \(\sum_{b\mid d}h(b)=h(d)/g(d)\). The CRT error is at most
\(\sum_{d,e\le z}\nu([d,e])\le(\sum_{d\le z}\nu(d))^2\le z^4\), since \(\nu(d)\le d\) and \(\sum_{d\le z}d\le z^2\) for \(z\ge1\). Therefore the count, uniformly in the original phases and in \(r\), is at most
\[
 Y/G(Y^{1/8})+\sqrt Y \qquad (Y\ge1). \tag{2}
\]
It does not require the CRT period to be below \(Y\). When each \(\nu(p)=1\), one can use error \(z^2\) instead and exponent \(1/4\) in (2).

## 3. Pass to harmonic exposure and sum by owner

The term \(b=0\) contributes at most \(1/(mr)\). For \(b\ge1\), \(1/(a_m+mk)\le 1/(m q b)\). Partial summation in (2) bounds the \(1/b\) sum by
\[
 4+\int_1^Y\frac{dt}{tG_m(t^{1/8})}
 \le J_m(z_m)+\frac{\log Y}{G_m(z_m)}.
\]
This also bounds the empty sum if \(Y<1\), using \(\log^+Y\). The additive \(4\) covers the endpoint at most two and the integrated \(t^{-3/2}\) at most two. Summing over \(r\) with \(Y\le X\) gives an owner harmonic bound
\[
 \frac1m\left(\ell_m+w_m J_m(z_m)+
                     \frac{w_m\log X}{G_m(z_m)}\right).
\]
For a tail of actual owners, divide by \(\log X\), apply (1), then send the starting modulus to infinity. A fixed finite prefix has logarithmic density equal to its periodic Haar mass; finite activation omissions do not affect it. This gives the claimed equality.

The whole selected prime sieve has width \(V_m=\prod_p(1-\nu_m(p)/p)\). There is a simple effective choice of level. On squarefree divisors give \(d\) probability \(h_m(d)V_m\). Then the prime inclusion indicators are independent of means \(g_m(p)\), so
\[
 L_m=\mathbb E[\log d]=\sum_p g_m(p)\log p .
\]
Taking \(z_m=\exp(2L_m)\) gives \(G_m(z_m)\ge (2V_m)^{-1}\) by Markov (and directly for an empty bank). Thus it is enough that the mixed Haar widths \(w_mV_m/m\) be summable and that the integrated startup price still be negligible. This \(z_m\) can be far smaller than the full product of chosen primes.

## 4. A strict comparison to short projections

Take every prime modulus with residue zero. This is a known positive case; it tests the criteria, not the conjecture. On owner \(m=p\), choose \(q_m=1\), all earlier primes as the prime bank, and \(z_m=\sqrt p\). For \(1\le v\le z_m\) the sum \(G_m(v)\) is the full squarefree reciprocal totient sum, \(\gg 1+\log v\) because \(\varphi(d)\le d\) and squarefree integers have positive density. Thus the bulk series is bounded by a constant times \(\sum_p1/(p\log p)\), and the startup sum by \(O((1+\log\log X)^2)\), by the prime harmonic estimate. Both conditions hold.

In contrast, the smallest periodic superset of the exact row with period \(q\) only imposes \(k\not\equiv0\bmod r\) at earlier primes \(r\mid q\). Its width is at least \(\varphi(q)/q\gg1/\log(2q)\), by the Mertens product estimate. Consequently a uniformly logarithmic \(q_p=O(\log p)\) has width \(\gg1/\log\log p\), whose reciprocal-weighted sum over \(p\) diverges by partial summation from \(\sum_{p\le x}1/p=\log\log x+O(1)\). This shows why a small short-period projection is not the universal target. Conversely the present criterion can miss all exclusions supported on genuinely composite reduced periods unless the separate guard catches them. The remaining problem is to identify scale-dependent sieve tests for those interacting exclusions, not to assume them independent.

## 5. Conditional composite blocks

The same proof permits pairwise coprime block periods \(D_i>1\), not necessarily prime, in the \(b\)-coordinate after fixing \(r\). A block is any certified union of \(\nu_i\) banned residues modulo \(D_i\); it can encode several intersecting original rules. For each subset \(I\) of blocks, use size \(d_I=\prod_{i\in I}D_i\), and weight \(h_I=\prod_{i\in I}\nu_i/(D_i-\nu_i)\). All subset products are distinct by pairwise coprimality. In §2 ordinary squarefree divisibility becomes inclusion of subsets, the Möbius sign becomes \((-1)^{|I|}\), and CRT still gives \(\nu_{I\cup J}\) classes. Thus all formulas and the same \(z^4\) error hold. The effective log-level is \(\sum_i(\nu_i/D_i)\log D_i\). A completely banned block discards the entire phase outright.

In particular the conditioned bank may vary with \(r\). An earlier quotient ban modulo \(D\) on \(k\) becomes one ban modulo \(D/\gcd(D,q_m)\) on \(b\) if its residue is compatible with \(r\) modulo \(\gcd(D,q_m)\), and gives no constraint otherwise. After assigning those constraints to pairwise coprime blocks and lifting within each block to a common period, use the phase-dependent \(G_{m,r},J_{m,r},z_{m,r}\). Criterion (1) becomes
\[
 \sum_m\frac1{m q_m}\sum_{r\in S_m}G_{m,r}(z_{m,r})^{-1}<\infty,\qquad
 \sum_{m\le X}\frac1m\left(\ell_m+
    \frac1{q_m}\sum_{r\in S_m}J_{m,r}(z_{m,r})\right)=o(\log X).
\]
For discarded phases, omit the first address and both late terms. Conditioning can therefore remove a shared prime support from several interacting exclusions rather than treating those original tests independently. For example if two quotients have reduced periods \(6\) and \(10\), conditioning on \(q_m=2\) leaves independent periods \(3\) and \(5\) in each compatible phase. The cost of the conditioning is still charged at the first address. Choosing a cheap conditioning modulus so the remaining mixed-period components are small is an open structural step.
