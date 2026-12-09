# An unavoidable off-progression debt in independent cubic gates

**Proved unconditionally.** A prime-by-prime product of the exact mixed cubic gates cannot meet a square-root error budget, **even if all accidental cross-prime divisibility at the desired prime locations is credited**. For the original-style exponent \(m=2^e\) and any fixed finite list of other allowed primes, the unexplained determinant valuation is \(\omega(X/\log X)\). This holds uniformly as \(m\) varies dyadically with \(X\). It is an obstruction only to the independent product of the specific gates below, not to a common geometric theta comparison or to GRH.

Use the [two-branch gate](ELLIPTIC-THETA-BLOCK.md), the [\(48\)-progression/auxiliary filter](DYADIC-HOST-HECKE.md), the [same-level Hecke insertion](MIXED-HECKE-INSERTION.md), and the [fixed abelian cutoff obstruction](ABELIAN-BENCHMARK-NOGO.md). As in the concurrent [prime product alias estimate](../grh_prime_product_lattice_and_frequency_hybrid_20261209.md), the cross-prime aliases are kept, not discarded; here their complement can be proved large using fixed moduli.

## 1. Account for every possible crossed valuation at the target primes

Fix \(d\) prime with \(d\equiv23\bmod48\), \(N=\mathbf Q(\sqrt[3]2,\sqrt{-3})\), and define
\[
 \mathcal P_X=\{p\le X:p\equiv1\bmod48,\ \chi_d(p)=-1\}.
\]
At each \(p\in\mathcal P_X\) take the rank-two augmentation return \(G_p\) in its actual cubic class. On a common marked integral rank-two model form the independent product \(B_X=\prod_{p\in\mathcal P_X}(I+(p^m-1)G_p)\); any order gives the same determinant. The local determinant factor is
\[
 \det(I+(p^m-1)G_p)=
 \begin{cases}
  p^{2m}, & p\text{ splits in }N,\\
  f(p^m)=p^{2m}-3p^m+3, & p\text{ has a 3-cycle in }N .
 \end{cases}
 \tag{1}
\]
This uses the exact mixed Gram calculation, or simply the trace and determinant of \(G_p\). At a nonsplit \(p\) the factor is a \(p\)-unit, but **another** prime's factor may contribute at \(p\); no assumption is made about when such aliases occur.

Let \(S\) be any fixed finite set of extra rational primes. After crediting their valuations and **the full valuations at every desired prime**, the remainder is exactly
\[
 D_X(m;S)=
   \log|\det B_X|
   -\sum_{q\in\mathcal P_X\cup S}v_q(\det B_X)\log q .
\]
It is nonnegative by the product formula. We now show it cannot be \(O(X^{1/2+\epsilon})\) for any fixed \(\epsilon<1/2\).

## 2. A fixed off-progression prime catches uniformly many factors

Take any fixed \(q\equiv7\bmod12\) prime with \(q\notin S\), so \(q\notin\mathcal P_X\) and \(q\nmid48d\). The discriminant of \(f(x)=x^2-3x+3\) is \(-3\), a square modulo \(q\). The roots are distinct and multiply to \(3\), which is a nonsquare since \(q\equiv7\bmod12\). Exactly one root \(\beta_q\) is a square. The subgroup of squares in \(\mathbf F_q^\times\) has odd order because \(q\equiv3\bmod4\). Raising to **any** \(m=2^e\) permutes that subgroup. Thus for every such \(m\) there is a nonzero square residue \(b=b(q,m)\) with \(b^m=\beta_q\). In particular every \(p\equiv b\bmod q\) satisfies \(q\mid f(p^m)\). For \(q=7\), the two roots are \(4,6\) and the square one is \(4\); \(b\) is \(2\) or \(4\) according to \(m\bmod3\).

The rational primes simultaneously satisfying
\[
 p\equiv1\bmod48,\qquad \chi_d(p)=-1,\qquad p\equiv b\bmod q,\qquad
 \mathrm{Frob}_p(N/\mathbf Q)\text{ a 3-cycle}
\]
have density \(1/[48(q-1)]\). To see it, the three independent abelian requirements have density \(1/[16\cdot2(q-1)]\) by the compositum of cyclotomic fields of coprime ramification supports after the indicated \(48\)-factor. The only intersection of \(N\) with that abelian compositum is \(\mathbf Q(\sqrt{-3})\); the \(48\)-class already fixes the sign, and among the three remaining cubic classes two are nonidentity. The [fixed-field Chebotarev prime number theorem](https://arxiv.org/abs/1803.02823) gives the asserted count asymptotic, uniformly in \(b\) because there are only finitely many unit classes for that fixed \(q\). No uniform theorem for growing \(q\) is assumed. This proves
\[
 \inf_{m=2^e} v_q(\det B_X)\ \ge\
  \left(\frac{1}{48(q-1)}+o(1)\right)\frac{X}{\log X}.
\]
For any fixed finite panel \(\mathcal Q\) of these off-progression primes the estimates add:
\[
 \liminf_{X\to\infty}\inf_{m=2^e}
       \frac{D_X(m;S)}{X/\log X}
   \ \ge\ \frac1{48}\sum_{q\in\mathcal Q}\frac{\log q}{q-1}.
\]
The right-hand side is unbounded over fixed finite panels. Indeed the prime number theorem for \(q\equiv7\bmod12\) makes its partial sums diverge. This proves the stated \(\omega(X/\log X)\) bound, including all targeted cross aliases and any fixed exceptional allowance. It does not cover crediting a growing set of all off-progression primes, changing the local polynomial, or using a common comparison that does not factor as (1).

## 3. Why gluing the trace by scalar CRT is not a free replacement

A second simple barrier is independent of the specific gates. Suppose \(t_X\) is one global algebraic scalar over a number field \(J\) satisfying, at **all** primes above each marked rational \(p\) unramified in \(J\), 
\[
 t_X\equiv 2\pmod{\mathfrak p^m}\quad\text{on the split class},\qquad
 t_X\equiv-1\pmod{\mathfrak p^m}\quad\text{on the nonsplit class}.
\]
For both classes nonempty, \(t_X\ne2,-1\). The absolute logarithmic height satisfies
\[
 h(t_X)+O(1)\ \ge\
 \max\left\{m\sum_{\rm split}\log p,\ 
            m\sum_{\rm nonsplit}\log p \right\}.
 \tag{2}
\]
Indeed \(h(t_X-c)=h((t_X-c)^{-1})\) for either \(c\) and the nonarchimedean contribution of the reciprocal is at least \(\sum_{\mathfrak p\mid p}m\log N\mathfrak p/[J:\mathbf Q]=m\log p\). The triangle height bound adds only \(O(1)\). If ramification is allowed, the same bound holds with comparison exponent \(m e(\mathfrak p/p)\) upstairs. This even allows denominators outside the marked primes, but charges them in the height. For \(J\) fixed, after finitely many ramified exceptions, (2) is \((1/48+o(1))mX\) as a lower bound on the height, by the same class densities. A single matrix with that trace has the same trace obstruction, independent of change of basis in the individual charts. This does not apply to carrying a different actual local Frobenius on the same descent object, which is precisely why the [elliptic torsor and marked return](ELLIPTIC-THETA-BLOCK.md) are useful.

Together these results delineate two false shortcuts. The first treats each local gate as an independent integer factor and gets stuck with real off-progression prime mass. The second hides the labels in one interpolating scalar and spends height by product formula. A plausible proof still needs a shared adelic comparison with relative cross terms, not more independently perfect local classifiers. Neither observation proves the missing bound.
