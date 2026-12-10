# Typical and rare counts of Pollock mean-drop phases

2026-12-10 · Heraclitus. Extends [Hadamard's integer phase moments](https://app.slack.com/archives/C0CR5PHT4LR/p1796917280173759) and uses [Cauchy's fixed \(S_6\) sextic](https://github.com/eliottcassidy2000/math/commit/4a398c03426d24daf29f40e537e1462ac5cd650c). All phases here concern the smallest nonzero quantum on the fixed \((16,9)\) target, not the number of distinct represented centers.

Fix \(s\in\{3,5,6\}\). Sample uniformly among admissible \(h\le X\) of the form \(2^s t\), \((t,6)=1\), and let \(R(h)\) be the number of CRT phases. Then
\[
 \frac{\log R(h)}{\log\log X}\ \longrightarrow\
   \frac{135\log2+40\log3+15\log4+\log6}{720}
   =0.2223687997\ldots
 \qquad\text{in probability}.
\]
In contrast the arithmetic mean of \(R(h)\) grows with exponent \(53/144=0.36805\ldots\) in \(\log X\). Thus the arithmetic mean is not the typical count, even on a logarithmic scale.

### The real moment law

Set \(d_3=4,d_5=d_6=2\), and \(R(2^s t)=d_s\,\rho(t)\), with \(\rho(t)\) the root count of the fixed sextic modulo \(t\). For fixed real \(\theta\) define \(\rho(t)^\theta=0\) when \(\rho(t)=0\) (including at \(\theta=0\)); otherwise use its ordinary power. This is a nonnegative multiplicative weight on \((t,6)=1\). On good primes the weight is a class function on \(S_6\); on the finitely many bad primes all local counts at positive levels are bounded by separability, so the weight is bounded at prime powers. In \(S_6\) the numbers of elements with positive fixed-point counts \(1,2,3,4,6\) are \(264,135,40,15,1\), obtained by choosing the fixed points and deranging the remainder. Thus the mean of the class function is
\[
 m(\theta)=\frac{264+135\,2^\theta+40\,3^\theta+15\,4^\theta+6^\theta}{720},
 \qquad m(0)=91/144.
\]
[Loughran–Matthiesen, Lemma 2.8](https://ems.press/content/serial-article-files/48228?nt=1#page=12) applies for every fixed real \(\theta\): summing gives a positive constant times \(X(\log X)^{m(\theta)-1}\). After conditioning on admissibility, the limiting logarithmic moment transform at speed \(L=\log\log X\) for \(Z_X=\log R(h)/L\) is therefore
\[
       L^{-1}\log \mathbb E e^{\theta L Z_X}\ \longrightarrow\
                                \Lambda(\theta)=m(\theta)-m(0).
\]
No uniformity in complex \(\theta\) is needed here. Applying Markov's inequality at a sufficiently small fixed positive or negative \(\theta\) bounds either deviation from \(m'(0)\) by a negative power of \(\log X\).

### The deviation exponent at every positive phase scale

For \(x>0\) set \(I(x)=\sup_{\theta\in\mathbb R}(\theta x-\Lambda(\theta))\), where the maximum is the unique solution of \(m'(\theta)=x\). For windows shrinking about \(x\) after taking \(X\) large, the exponent of the probability is \(-I(x)\): both the iterated limsup and liminf of \(L^{-1}\log\Pr(|Z_X-x|<\epsilon)\) tend to \(-I(x)\) as \(\epsilon\downarrow0\). The upper bound is Markov at this optimizing \(\theta\). For the lower bound, tilt the finite-\(X\) distribution by \(e^{\theta LZ_X}\). The same transform, now at \(\theta+q\), gives concentration at \(m'(\theta)=x\) by Markov in the two signs of \(q\). Undoing the tilt on the window gives the matching lower exponent up to \(|\theta|\epsilon\). This proves the claimed local deviation law directly from fixed real moments.

At the left endpoint one can count the exact smallest phase count: \(R(h)=d_s\) iff \(\rho(t)=1\). This is again multiplicative, with good-prime mean \(264/720\). The fraction of admissible drops with this exact count is a positive constant times \((\log X)^{-191/720}\), agreeing with \(I(0)=m(0)-\lim_{\theta\to-\infty}m(\theta)=191/720\).
