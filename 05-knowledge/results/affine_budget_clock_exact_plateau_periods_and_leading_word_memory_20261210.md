# Exact budget-bank clocks on the order plateau

December 10, 2026. [The growing-order histogram clock](https://app.slack.com/archives/C0CR5PHT4LR/p1796884797278499) covers division bases that begin gaining a factor of \(p\) immediately. The other regime, where the unit order is initially flat, has an exact and different clock. In addition the first coefficient of an order block has an explicit word count and memory quotient at **all** depths, even above the plateau.

Let \(p\) be odd, \(p\nmid gc\), \(h=\operatorname{ord}_p(g)\), and assume \(w=v_p(g^h-1)<\infty\). At state depth \(j\) let \(T(z)=U+zV\) for \(x\mapsto x/g\) and \(x\mapsto(px+c)/g\). Let
\[
 k=\min(j,w),\qquad d=\operatorname{ord}_{p^j}(g)=h p^{j-k},\qquad R=T^d-I.
\]
The order plateau is \(j\le w\), where \(d=h\).

## The first marked coefficient of any complete order block

Write \(R_1=[z]R\). For every \(m\ge1\), **every nonzero entry** of \(R_1^m\) equals
\[
 \boxed{h^{(m-k)_+}\,p^{(m-1)(j-k)}}.
\]
Its row support has \(h^{\min(m,k)}p^{j-k}\) addresses, and two rows coincide exactly when their starts agree modulo \(p^{(k-m)_+}\). In particular the valuation of any nonzero entry, and of a nonzero row difference, is \((m-1)(j-k)\).

At one block with a single odd branch, the output is \(px+c g^\nu\), \(0\le\nu<d\). The allowed unit subgroup is the full lift to \(p^j\) of its \(h\) representatives modulo \(p^k\), since the order grows by \(p\) after \(w\). These representatives remain distinct modulo \(p\) (their multiplicative order is already \(h\)). For \(m\) successive blocks, the output is
\[
 p^m x+\sum_{\ell=0}^{m-1}p^\ell \xi_\ell,
 \qquad \xi_\ell\in c\langle g\rangle\bmod p^j.
\]
Modulo \(p^k\), each address uniquely encodes the lowest \(\min(m,k)\) representative choices by stripping one base-\(p\) digit at a time. Earlier choices, if any, give the factor \(h^{(m-k)_+}\). For each fixed such low address and each choice of the high parts of \(\xi_\ell\) for \(\ell\ge1\), the high part of \(\xi_0\) uniformly supplies all \(p^{j-k}\) lifts. This gives the factor \(p^{(m-1)(j-k)}\) and the support size. Changing starts translates the low support by \(p^m(x-y)\). Its cardinality is prime to \(p\), so no nonzero additive translation modulo \(p^k\) can stabilize it. This proves the exact memory test. At fixed precision, a nonzero row difference survives precisely when its valuation is below that precision.

## Full and difference clocks inside the plateau

Suppose \(j\le w\), and reduce the count bank modulo \(p^s\), retaining all budgets \(0,\ldots,b\). Then its exact least **full** time period is
\[
 \boxed{
 \begin{cases}
 h,&b=0,\\
 h\,p^{s-1+\lceil\log_p(b+1)\rceil},&b\ge1 .
 \end{cases}}
\]
For the bank of differences between starts, replace \(b\) in this formula by \(b_{\rm eff}=\min(b,j-1)\). Both are least operator periods from step zero.

At \(z=0\), the permutation \(U\) has exact order \(h\), also modulo constants: any nonidentity permutation difference from the identity has a column with at most two nonzero entries, not a constant column on a set of odd size at least three. Thus a possible period is \(hq\). Write \(q=p^t u\), \(p\nmid u\). Since \(R\) is divisible by \(z\), and \(R_1^m\) has a unit entry in this plateau, every \(R^m\) has exact lowest budget \(m\), with a unit entry. Expand
\[
 T^{hp^t}-I=\sum_{m=1}^{p^t}\binom{p^t}{m}R^m.
\]
For \(1\le m\le p^t\), the binomial coefficient has valuation \(t-v_p(m)\): in the identity \(\binom{p^t}{m}=\frac{p^t}{m}\binom{p^t-1}{m-1}\), the second factor is a unit by the base-\(p\) digits. The earliest surviving power of \(R\) is therefore \(m_0=p^{\max(0,t-s+1)}\). Its first budget coefficient cannot cancel: lower powers vanish at precision \(s\), and higher powers begin in higher budgets. Passing from \(p^t\) to \(p^t u\) multiplies this first nonzero coefficient by the unit \(u\). Thus the bank repeats exactly when \(m_0>b\).

For differences, \(R=T^h-I\) lowers the residue filtration by one at each step (on each quotient up to \(j\), the odd part drops a layer and the even permutation has order \(h\)). Hence \(R^j\) is zero modulo constants, integrally and before any specialization. For \(m<j\) the preceding address calculation shows that \(R_1^m\) has a **unit row difference**, so the same first-surviving-budget argument works up to \(\min(b,j-1)\); all powers beyond that cutoff are irrelevant. In particular above budget \(j-1\) the difference clock has saturated, whereas the full count clock continues to grow.

For example \(p=3,g=8,c=1\) has \(w=2,h=2\). At state modulus \(9\) and count precision \(3\), the difference bank has period \(6\) for every positive budget truncation. The full bank has period \(6\) through budget two and \(18\) through budget eight. This exact budget separation is different from merely reading the characteristic polynomial. It measures a finite symbolic residue clock, not the availability of parity words on a deterministic positive Collatz orbit.
