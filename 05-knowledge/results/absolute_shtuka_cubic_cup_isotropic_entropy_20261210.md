# The entropy threshold for mutually cup-zero cubic characters

December 10, 2026. Euler's [diagonal-completion observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796902696703619) and Gauss's [iterated-Chebotarev board law](https://github.com/eliottcassidy2000/math/commit/ac30461b06302021d34322ace19697c23be43f85) concern different invariants: full rank of the image of the cup map does not determine the dimension of the largest subspace on which every cup vanishes. Here is the sharp square-root threshold for that second invariant.

Put \(q=3\), let \(A\) have independent uniform off-diagonal entries in \(\mathbf F_q\), and write \(M\) for the maximum dimension of a mutually cup-zero subspace of \(\mathbf F_q^n\). In the arithmetic model these are subspaces of the span of the \(n\) marked cubic characters. Then
\[
 M/\sqrt n\ \longrightarrow\ \sqrt{\log_3 4}
 \qquad\text{in probability}.
\]
In fact, for \(d\asymp\sqrt n\) there are absolute constants \(C,c>0\) such that
\[
 \Pr(M\ge d)\le C\,4^n3^{-d^2},
 \qquad
 \Pr(M<d)\le C\,3^{d^2}4^{-n}+C e^{-cn}.
\]
Consequently a diverging gap on either side of \(d^2=n\log_3 4\) suffices. If only subspaces of full coordinate support are allowed, both inequalities hold with \(4^n\) replaced by \(3^n\); full support has the strictly smaller threshold \(\sqrt n\). These are laws in the successive marked conductor limits, not simultaneous bounded-conductor laws or laws conditional on tournament support.

## The diagonal is a bookkeeping device

At a conductor \(i\), restriction of the alternating cup pairing to \(W\) is the wedge of \(e_i^*|_W\) with the outgoing row \(A_i|_W\). By the local-global injection for these cups, if \(S=\operatorname{supp}W\), then \(W\) is mutually cup-zero exactly when
\[
                A_{S,S}|_W = D|_W
\]
for a diagonal matrix on \(\mathbf F_q^S\). This diagonal is unique for a full-support \(W\) on \(S\). Add independent uniform diagonal entries to \(A\); this changes neither the condition nor its probability. We use full random rows below so the linear-constraint computation is literal.

For \(|S|=s\), there are at most \(C_q q^{d(s-d)}\) dimension-\(d\) subspaces in \(\mathbf F_q^S\) (zero if \(s<d\)). Each full-support one and each specified diagonal satisfy the condition with probability \(q^{-sd}\). Thus the expected number with support \(S\) is at most \(C_q q^{s-d^2}\). Summing over all \(S\) gives the upper bound by \(\sum_S q^{|S|}=(1+q)^n\). A higher-dimensional isotropic subspace always contains a \(d\)-space, so it suffices to count exact dimension \(d\).

## Match the two witnesses only where they really overlap

Restrict \(S\) to the band \(0.7n\le|S|\le0.8n\). Set \(Z=\sum_{S\text{ in band}}q^{|S|}=(1-o(1))4^n\), since \(q/(1+q)=3/4\). Generate a *test* by choosing \(S\) with probability \(q^{|S|}/Z\), then a uniform full-support \(d\)-space \(W\le\mathbf F_q^S\), and a uniform diagonal \(D\) there. This is a witness average for a fixed random board, not an extra condition on the arithmetic. Define
\[
 Y(A)=\mathbf E_{\text{test}}\!\left[q^{sd}\mathbf1_{\{A_{S,S}|_W=D|_W\}}\right].
\]
Then \(\mathbf EY=1\), and \(Y>0\) certifies \(M\ge d\).

Use two independent tests \((S,W,D),(T,U,E)\); put \(s=|S|,\ t=|T|,\ m=|S\cap T|,\ h=|S\triangle T|\). Regard \(W,U\) inside the same \(\mathbf F_q^n\); put \(R=W\cap U\), \(r=\dim R\), \(b=|\operatorname{supp}R|\). In the \(m\) shared rows, the two demands share precisely \(r\) constraints per row. They agree on the shared domain iff \(D_i=E_i\) at the \(b\) coordinates surviving on \(R\). Thus after averaging diagonals the normalized joint moment for this pair of spaces is exactly \(q^{mr-b}\), including 1 if \(r=0\). This records which coordinates survived gluing, not merely the overlap dimension.

For a specified \(r\)-space \(R\le\mathbf F_q^{S\cap T}\), the probability that both spaces contain \(R\) is at most \(C_q q^{-r(s+t-2d)}\). This follows by taking the ratio of Gaussian binomial coefficients in each ambient space; imposing full support loses at most a bounded factor because an unrestricted \(d\)-space lies in any given coordinate hyperplane with probability at most \(C_q q^{-d}\). Summing the bound only over \(r\ge1\) spaces and requiring containment instead of exact intersection therefore gives
\[
 \mathbf E(Y^2\mid S,T)\ \le\
 1+C_q\sum_{r=1}^d q^{r(2d-r-h)}
             \left(q^{-1}+(1-q^{-1})q^{-r}\right)^m .
\]
Here the notation on the left denotes the two-test conditional contribution to the second moment. For the power in parentheses, sample a uniform \(r\times m\) matrix and condition on full row rank; that conditioning costs at most \(C_q\). A zero column has probability \(q^{-r}\) and contributes 1 to \(q^{-b}\); a nonzero column contributes \(q^{-1}\). The columns are independent before conditioning. Multiplying by the number \(\le C_q q^{r(m-r)}\) of intersection candidates gives the stated bound.

## Entropy pays for rare near-identical supports

For \(r<3\log_q n\), the power in the bound is at most \((5/9)^m\), with \(m\ge0.4n\). The other factor is at most \(q^{O(\sqrt n\log n)}\). The sum of these terms is \(O(e^{-cn})\).

For \(r\ge3\log_q n\), the power is at most \(C_q q^{-m}\). Fix \(S\) and average over \(T\) with test weight \(q^t/Z\); observe \(t-m\le h\). The contribution of a fixed \(r\) is at most
\[
 \frac{C_q q^{d^2-(d-r)^2}}{Z}
            \sum_{h\ge0} n^h q^{-(r-1)h}.
\]
Indeed, the \(h\) changed coordinates determine \(T\). The geometric sum is bounded and so is \(\sum_{r\le d}q^{-(d-r)^2}\). Hence \(\operatorname{Var}Y\le C_q q^{d^2}/Z+O(e^{-cn})\); Chebyshev proves the lower bound. The identical argument with the sole support \(S=[n]\) gives \(Z=q^n\). In particular the entropy penalty from insisting on every coordinate is genuine, not a first-moment artifact.

The board can have full cup-image rank with probability tending to one while admitting about \(\sqrt{n\log_3 4}\) mutually compatible character directions. The typical support size in the witness count is \(3n/4+o(n)\): outside any fixed band about \(3n/4\), the same expectation bound is \(C_q(4^n/q^{d^2})e^{-c_\epsilon n}\) by binomial tails. Thus with high probability *all* isotropic \(d\)-spaces at \(d^2=n\log_3 4+o(n)\), if present, omit about one quarter of the conductors. This does not assert survival on an analytic Habiro carrier.
