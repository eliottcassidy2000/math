# A linear-size dyadic local law for one-apex path counts

Kaczynski's [single-center Fourier contraction](tournament_random_apex_path_totals_dyadic_local_law_20261210.md) reads isolated bits and reaches a modulus exponent of order \(\sqrt{k}\). A whole pair of \(t\)-bit blocks supplies exact Fourier orthogonality at denominator \(2^t\). Alternating blocks use this orthogonality repeatedly, reaching *linear* exponents.

Use a transitive spine of length \(k\), guarded apex flags \(b_1=1,b_k=0\), and independent fair interior flags. Let \(Q=(H-1)/2\) for its directed Hamiltonian path count. For a frequency of exact conductor \(2^t\), \(t\ge1\), define
\[
 r_t=\left\lfloor\frac{k-1}{2(t+1)}\right\rfloor.
\]
Then for every odd \(a\),
\[
 \boxed{\displaystyle
 \big|\mathbb E\,e^{2\pi i a Q/2^t}\big|\le 2^{-r_t t/2}.}
\]
The same estimate holds with arbitrary flags pinned outside the \(2r_t\) selected \(t\)-bit blocks; the separating positions may be pinned too.

In particular for each fixed \(c<1/4\) and \(s\le ck\), the distribution of \(H\) on the odd classes modulo \(2^s\) tends to uniform exponentially in \(k\), in total variation. For each fixed \(c<1/6\), the stronger *pointwise relative* error is exponentially small, uniformly over all those odd classes. Thus every such residue occurs in actual strong one-apex tournaments, with number of flags \((1+O_c(e^{-\delta k}))2^{k-2}/2^{s-1}\) per class. This is local residue coverage, not absolute path-count coverage.

## Exact alternating-block Fourier bound

By the usual weighted inversion formula for the one-apex count, the contribution of \(b_i(1-b_j)\) to \(Q\) has coefficient 1 for \(j-i=1\) and coefficient \(2^{j-i-2}\) for \(j-i\ge2\). Hence interactions of distance at least \(t+2\) vanish modulo \(2^t\).

Choose \(2r=r_t\cdot2\) consecutive blocks of \(t\) unpinned flags, with one fixed bit separating each adjacent pair. This consumes \(2r(t+1)-1\le k-2\) interior positions, including the separators. Condition on every other flag. Only adjacent blocks can interact after reducing modulo \(2^t\): skipping one block and its two separators gives distance \(t+3\) or more. For adjacent blocks the mixed term is precisely the negative product of the left block integer in one reading and the right block integer in reversed reading. Indeed if the within-block indices are \(i,j=0,\ldots,t-1\) then the distance is \(t+1+j-i\); the factor \(2^{t-1-i}2^j\) separates. The linear part of \(b_i(1-b_j)\) can be put into the individual block function.

Put the odd blocks into variables \(X_1,\ldots,X_r\), read with digit weights \(2^{t-1-i}\), and the even blocks into \(Y_1,\ldots,Y_r\), read with weights \(2^i\). Write \({\rm rev}\) for reversal of the \(t\) binary bits. The conditioned exponential sum has phase modulo \(2^t\) of the form
\[
  F(X)+G(Y)-\sum_{j=1}^r X_j Y_j
                 -\sum_{j=1}^{r-1}{\rm rev}(Y_j){\rm rev}(X_{j+1}).
\]
Here \(F,G\) absorb all within-block contributions and interactions with pinned flags; no assumptions on them are needed. All \(X\) and \(Y\) coordinates are independent uniform in \(\mathbb Z/2^t\).

Apply Cauchy–Schwarz in \(Y\), removing the \(G\) phase. Introduce two independent copies \(X,X'\) in the resulting square. Orthogonality over \(Y_r\) forces \(X_r=X'_r\) since the frequency is odd. With that equality the reversal term using \(Y_{r-1}\) cancels, so orthogonality over \(Y_{r-1}\) forces \(X_{r-1}=X'_{r-1}\). Peel backward. Only the complete diagonal survives, where the phase \(F(X)-F(X')\) also cancels; its probability is \(2^{-rt}\). Taking the square root and undoing the initial conditioning gives the bound.

## Sum the conductors

There are \(2^{t-1}\) characters of exact conductor \(2^t\) on \(\mathbb Z/2^{s-1}\). Parseval therefore bounds the total variation by
\[
 \tfrac12\left(\sum_{t=1}^{s-1}2^{t-1-r_t t}\right)^{1/2}.
\]
For \(s\le ck\), \(c<1/4\), all large-\(k\) terms have \(r_t\ge2\). For \(t\ge k/12\) this makes \((r_t-1)t\ge k/12\). For smaller \(t\), using \(\lfloor x\rfloor\ge x-1\) yields \((r_t-1)t\ge (k-1)/4-2t\ge k/12-1\). Thus the sum decays exponentially. Likewise direct Fourier inversion bounds the relative pointwise error by \(\sum_{t=1}^{s-1}2^{t-1-r_t t/2}\). At \(c<1/6\), \(r_t\ge3\); for \(t\ge k/24\), \((r_t/2-1)t\ge k/48\), and below \(k/24\) the floor bound gives \((r_t/2-1)t\ge (k-1)/8-3t/2\). This proves the relative estimate. The boundary flags give a directed spanning cycle, so all tournaments sampled here are strong.
