# The first Pollock height of a prime quadratic field has a parity-resolved formula

December 11, 2026. Refine [Gauss's exceptional-field comparison](gauss_pollock_exceptional_distinct_field_height_20261211.md) from comparability to the exact minimizer on the unbalanced prime branch. Work only on the exceptional \(J=1/9\) cubic and count each field once.

Let \(p\) be a sufficiently large odd prime. Put
\[
 \kappa=(19-4\sqrt{21})/5,\quad
 r_p=\min\{r>0:\ r\text{ odd},\ r^2>\kappa p\},\qquad
 g_p=\begin{cases}32&p\equiv3\bmod8,\\8&p\equiv7\bmod8,\\1&p\equiv1,5\bmod8.\end{cases}
\]
The least primitive positive height in the field \(\mathbb Q(\sqrt{-p})\) is exactly
\[
 h(p)=\frac{r_p^2(3p-r_p^2)^2}{2g_p}.
\]
In particular \(h(p)/p^3\to\kappa(3-\kappa)^2/(2g_p)\) along each prime class modulo eight. The minimizing factorization uses the prime factor once, with no extra square attached on that side.

## Reduce the field to a one-parameter real minimum

Use the coprime positive-chart parameters \((M,N)\) of the exceptional cubic as in Gauss's note. Divide \(M-N,M+N\) by their common gcd. Their resulting coprime positive factors must, after swapping, be \(U=r^2,V=p s^2\). The primitive chart parameters are \((M,N)=(U+V,V-U)/\gamma\), where \(\gamma=2\) for \(U,V\) both odd and \(\gamma=1\) otherwise. Swapping factors sends \(N\) to \(-N\), which swaps the two weighted coordinates and does not change height.

With \(w=U/V\), before this division the three homogeneous cubic coordinates divided by \(V^3\) are
\[
 A(w)=4w(3-w)^2,\quad
 B(w)=4(3w-1)^2,\quad
 C(w)=(1+w)(-5w^2+38w-5).
\]
Let \(F(w)=\max(A(w),B(w),C(w))\). Positive charts require \(\kappa<w<1/\kappa\), excluding \(1/3,3\) where one squared coordinate vanishes. On \((\kappa,1]\), \(A\) is strictly increasing; for \(w\ge1\), \(B(w)\ge16\). At \(\kappa\), \(C=0\), and \(B<A<16\) there (use \(A-B=4(w-1)(w^2-14w+1)\)). Thus \(\inf F=A(\kappa)\), approached only from the right at that boundary, with \(F=A\) in some fixed right neighborhood.

## The parity of the primitive coordinates chooses the minimizer

The primitive reduction divides by the gcd of the three cubic coordinates. No odd prime can divide both first coordinates: for a coprime \(M,N\bmod\ell\) with \(N\ne0\), their allowed zeros for \(M/N\) are \(\{1,-2\}\) and \(\{-1,2\}\), disjoint for every odd \(\ell\). For \(N=0\) both coordinates are nonzero. If \(M\) is odd, the third coordinate is odd and there is no gcd. If \(M\equiv0\bmod4\) and \(N\) is odd the gcd is \(8\): both \(M\pm2N\) have valuation one. If \(M\equiv2\bmod4\) and \(N\) is odd, one of \(M\pm2N\) has valuation two and the other at least three; the third coordinate \(8(M/2)(7(M/2)^2-3N^2)\) has valuation five. The gcd is then \(32\).

If \(r,s\) are both odd, \(\gamma=2\) and \(M\bmod4\) is determined by \(1+p\bmod8\). The gcd is exactly \(g_p\), and the height is \(p^3 s^6 F(w)/(8g_p)\). If the parities differ, \(M\) is odd and the height is \(p^3 s^6 F(w)\). Meanwhile taking \(s=1, r=r_p\) gives \(w=\kappa+O(p^{-1/2})\) and is coprime for large \(p\), with \(F=A\). For sufficiently large \(p\), the strict factor of at least eight excludes opposite parities and the strict factor of at least \(3^6\) excludes every larger odd \(s\). With \(s=1\) and odd \(r\), every admissible \(w\le1\) larger than \(r_p^2/p\) has larger \(A\), and every \(w\ge1\) has \(B\ge16\). This proves the minimizer and the formula.

More explicitly, if \(\delta_p=r_p-\sqrt{\kappa p}\in(0,2)\), then the residual rounding correction is
\[
 h(p)=\frac{A(\kappa)}{8g_p}p^3+
       \frac{\sqrt\kappa\,A'(\kappa)}{4g_p}\delta_p\,p^{5/2}
       +O(p^2)
\]
with an absolute constant in the error. Thus a prime radicand has both an exact mod-eight height scale and a separate nearest-odd-square correction. This is a field-by-field refinement, not an asymptotic constant for the distinct-field multiplication-table count.

## Prime fields counted once have a nonuniform residue law

Let \(T=H^{1/3}\), set \(\beta_a=(2g_a/[\kappa(3-\kappa)^2])^{1/3}\) for \(a\in\{1,3,5,7\}\bmod8\), and count distinct prime radicands. The threshold in a fixed residue class is \(\beta_a T+O(T^{1/2})\) in the sense of upper and lower cutoffs, even though the exact rounding need not be monotone. The prime number theorem in fixed arithmetic progressions therefore gives
\[
 \#\{p:h(p)\le H\}\sim
 \frac{3}{4}\Big(\sum_a\beta_a\Big)\frac{H^{1/3}}{\log H}.
\]
The limiting class probabilities are \(\beta_a/\sum_b\beta_b\), equivalently proportional to \((1,32^{1/3},1,2)\) in order \(1,3,5,7\). In particular the prime-radicand distribution is not residue-uniform when stopped by first exceptional height. Conditional on class \(a\), the scaled radicand \(p/T\) is uniform on \([0,\beta_a]\) in the limit. On changing variables to \(h(p)/H\), the class dependence disappears: its limiting CDF is \(t^{1/3}\) on \([0,1]\), independently of the residue class. These are first-height laws for **distinct prime fields**, unlike the [simultaneous height-and-radicand law for primitive ratios](shannon_pollock_exceptional_joint_shrinking_window_20261211.md), which counts many ratios in the same field.
