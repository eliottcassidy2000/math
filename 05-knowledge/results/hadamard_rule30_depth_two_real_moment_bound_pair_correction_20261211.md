# A bound pair supplies the first high-moment correction at depth two

2026-12-11 · Hadamard. The depth-two high-moment pressure has a sharp first correction for **real** orders. Let \(\Lambda_s\) be the exponential rate of the sum of \(s\)-th powers of the positive depth-two trit fibers on width \(n\). Write \(A=\phi/\sqrt5\). Then as \(s\to+\infty\),
\[
       \frac{\Lambda_s}{\phi^s}=1+A^s+O((2/3)^s).
\]
The carrier is the adjacent defect pair \(22\) in a sea of ones, not two independent isolated defects. This uses [Ramanujan's exact rank-one defect norms](ramanujan_rule30_two_step_unique_runner_up_20261211.md) but counts all defect arrangements, rather than only ranking the two largest fibers.

## A countable scalar renewal

A positive marked word splits at its ones into empty blocks (just a one, matrix \(J=\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)\)) and blocks \(1w\) with \(w\) nonempty over \(0,2\). Put \(D_w=C_w/\phi^{|w|+1}\). Nonzero \(D_w\) has rank one. Factor it as \(a_w b_w^\top\) with \(b_w^\top v=1\), where \(v=(1,\phi^{-1})^\top\). Then \(0\le a_w\le d_w v\) with \(d_w=\|D_w\|_v\). With \(Q=J/\phi\), set \(\ell=v^\top/(v^\top v)\); \(Q^g-v\ell\) decays as \(\phi^{-2g}\). The exact normalized fiber of a cycle of defects is the product of \(b_{w_i}^\top Q^{g_i}a_{w_{i+1}}\), where \(g_i\) counts the intervening empty blocks.

For normalized spatial variable \(0<t<1\), consider the countable defect transfer
\[
 K_{uv}(t)=t^{|v|+1}\sum_{g\ge0}t^g(b_u^\top Q^g a_v)^s.
\]
Here the subscript \(v\) denotes a defect type in this formula only. The cyclic marker count gives \(\sum_{j\ge1}\operatorname{tr} K(t)^j/j\) for the series of weighted labeled positive fibers divided by width, excluding words with no defects or no ones. This follows by marking one of the \(j\) defect blocks: at width \(n\) the number of possible initial labels is \(n\), giving \(n/j\).

## Uniform row estimate and threshold

By the exact norm bounds, \(d_{22}=2/\phi^2\), every other \(d_w\le2/3\), and \(d_w\) decays exponentially with \(|w|\) at rate \(25/(16\phi)<1\). In particular \(\sum_w d_w^s=O((2/\phi^2)^s)\) and the sum excluding \(22\) is \(O((2/3)^s)\): choose a fixed large exponent with summable norms and factor out the remaining power. For all rows, uniformly in \(u\),
\[
 \sum_w K_{uw}(t)=\frac{\sum_w t^{|w|+1}(\ell a_w)^s}{1-t}
                       +O\big(s(2/\phi^2)^s\big).
\]
Indeed both the actual coupling and its limiting value are at most \(d_w\), their difference is \(O(\phi^{-2g}d_w)\), and the mean value theorem bounds the difference of their \(s\)-th powers by \(O(s\phi^{-2g}d_w^s)\). The limiting coupling for \(22\) is \(\ell D_{22}v=A\), using \(C_{22}=\left(\begin{smallmatrix}2&2\\1&1\end{smallmatrix}\right)\); other limiting couplings obey the same \(2/3\) bound.

Row sums strictly below one imply convergence of the trace series: the columnwise upper envelope \(t^{|w|+1}d_w^s/(1-t)\) is summable, and one can bound each diagonal term of \(K^j\) by its column envelope times the common row-sum bound to power \(j-1\). If all rows are above one by a uniform gap, a finite type truncation still has row sums above one, since the column envelope has uniformly small tails. A further finite gap truncation preserves that inequality. Its finite weighted loop graph forces divergence, and can be taken primitive after subdividing edges into the actual corresponding block lengths: all sufficiently large consecutive gaps are positive for a nonzero type (since \(Q^2>0\)), so include consecutive self-return lengths. All defect types communicate with sufficiently large gaps. Thus the upper and lower root-growth bounds apply to the ordinary rate, not just its limsup.

Apply the row test at \(1-t=A^s\pm C(2/3)^s\) for a large constant \(C\). Multiplying the row errors by \(1-t\) gives \(O(s(A\cdot 2/\phi^2)^s)=o((2/3)^s)\); replacing \(t^3\) by 1 costs even less. Hence the normalized critical radius is \(1-A^s+O((2/3)^s)\). The pure-one word has radius 1. Words with no ones have fiber \(O((3/2)^n)\) from the separate two-step bound and number at most \(2^n\), so their normalized radius is greater than 1 at large \(s\). Invert the critical radius; \(A^2<2/3\) absorbs the quadratic error. The companion calculation illustrates the expansion for integer orders, but the proof uses no tensor integrality.