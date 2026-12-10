# Inverting the top wild Fourier band on marked coefficients

December 10, 2026. The [wild frequency-window formula](mixed_wild_critical_frequency_window_exact_20261210.md) gives the decay and finite signatures of a critical chart. For charts at the **same center with the same exponent**, the top terminal band has a sharper inverse: it is exactly the variance of the marked coefficients over the last residue digit, plus a total-mass term. In the pure order-\(p\) case, that one band already determines every coefficient weight.

Fix an odd prime \(p\), an exponent \(e\) with \(b=v_p(e)\ge1\), and \(g=\gcd(e,p-1)\). Let \(q=p^{b+1}\) and let \(H\subseteq(\mathbb Z/q)^\times\) be the subgroup of Teichmüller \(e\)-th powers, of order \((p-1)/g\). A coefficient unit is marked exactly by its coset \(U\in G=(\mathbb Z/q)^\times/H\): changing it by an \(e\)-th power in \(\mathbb Z_p^\times\) gives the same law. Suppose it has signed weight \(w_U\), and put \(W=\sum_Uw_U\). The map \(\pi:G\to(\mathbb Z/p^b)^\times/\overline H\) has fibres of size \(p\); write \(\overline w_{\pi(U)}\) for their means.

After removing the common geometric conductor factor and center phase, let \(A(a)\) be the primitive terminal Fourier coefficients at depth \(b+1\). Then
\[
\boxed{\quad
\frac1{\varphi(q)}\sum_{p\nmid a\bmod q}|A(a)|^2
=\frac{|W|^2}{p^2}+\frac gp\sum_{U\in G}|w_U-\overline w_{\pi(U)}|^2 .
\quad}
\]
Consequently the top-band kernel consists exactly of the weights constant on each last-digit fibre with total sum zero. Its dimension is \(g p^{b-1}-1\). In particular for \(e=p\) this dimension is zero: there are \(p\) marked coefficient classes, and all their weights are recoverable from the top band alone, without any sparsity condition. More generally no nonzero invisible difference can involve fewer than \(p\) marks.

## Proof

In the terminal band at depth \(b+1\), the one-slot input-residue law on \(\mathbb Z/q\) has mass \(1/p\) at zero, plus mass \(g/p\) on each point of its unit coset. Thus the signed law \(f\) has mass \(W/p\) at zero and mass \(gw_U/p\) at each point of \(U\). Its Fourier transform is \(A\). Let \(\mathsf P f\) be the averaging projection on fibres of reduction mod \(p^b\). Primitive characters of order \(q\) form the orthogonal complement of the characters factoring through \(\mathbb Z/p^b\), so
\[
\frac1{\varphi(q)}\sum_{p\nmid a}|A(a)|^2
=\frac{q}{\varphi(q)}\sum_{x\bmod q}|f(x)-\mathsf P f(x)|^2.
\]
On a unit fibre the \(p\) points correspond one-to-one to one fibre of \(\pi\), and each coefficient coset is represented at \(|H|\) such points across the fibres. The unit contribution is \((q/\varphi(q))|H|(g/p)^2\) times the squared coefficient deviations, i.e. \(g/p\) times that sum. In the fibre of zero, the only nonzero entry of \(f\) can be \(W/p\); subtracting its fibre mean has squared mass \((1-1/p)|W/p|^2\), giving the other term. This proves the identity and its exact kernel.

The inverse is operational: inverse Fourier transform the primitive band to recover \(f-\mathsf P f\). The zero fibre gives \(W\); the unit fibres give the differences from their fibre means. If the kernel is nontrivial, the next terminal band recovers the missing means after multiplying by the known pushforward factor. Repeating down to depth one recovers every weight. This is the finite coefficient counterpart of the center-separation rule; it is not a prime-side signed-energy estimate.
