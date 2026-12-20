# Euler characteristic takes \(9^F\) four-color samples, not \(2^F\)

[The orientation test](https://github.com/eliottcassidy2000/math/blob/a3db1f247d6561316487ac2d64af4a2eb99c2270/research/erdos-gilbreath-a4-surface-orientation-sample-complexity.md) compares opposite orientabilities at the same Euler characteristic. Here compare fixed distinct Euler characteristics \(\chi_0,\chi_1\) at the **same orientability**, with \(F\) faces and independent relabelings. Put \(\Delta=3^{\chi_1}-3^{\chi_0}\), and \(d=3\) in the orientable case or \(d=1\) in the nonorientable case. With full per-face counts, at \(N_F\sim t9^F\) the optimal equal-prior error tends to
\[
 \Phi\left(-\frac{|\Delta|\sqrt t}{2\sqrt d}\right).
\]
With only one independently encoded bit per face, for nonorientable surfaces the sharp scale is instead **\(11^F\)**. The deterministic bit “all four colors fixed?” attains it, with limiting error \(\Phi(-|\Delta|\sqrt t/2)\) at \(N_F\sim t11^F\).

## Full-count score

Use the [tetrahedral character expansion](https://github.com/eliottcassidy2000/math/blob/426c48dba9ae3cdb1566cdf65d857d006ba16356/research/euler-gilbreath-four-color-surface-tv-optimal-face-read.md). The single-face product reference probabilities of \(z=4,0,1\) are \(1/12,1/4,2/3\). The three-dimensional character is \(j(z)=3,-1,0\) on those values. Write \(J=\prod_f j(z_f)\), and remove the three-dimensional term to define a reference law \(P_*\) retaining only the trivial term and, if orientable, the complex orientation term. This is a probability law: its density relative to the product reference is \(1\) in the nonorientable case and \(1+2(-1/2)^K\ge0\) in the orientable case, where \(K\) counts values equal to 1. On the support of \(J\) this density equals \(d\).

The full law of Euler characteristic \(\chi\) has density \(1+\lambda U\) relative to \(P_*\), with \(\lambda=3^\chi\) and \(U=3^{-F}J/d\); on null reference cells define \(U=0\). Under \(P_*\),
\[
 E U=0,\qquad E U^2=d^{-1}9^{-F},\qquad E|U|^3=d^{-2}(5/54)^F.
\]
Indeed the product-reference second and absolute third moments of \(j\) are \(1\) and \(5/2\). At \(N_F\sim t9^F\), the total third moment tends to zero. Thus states where \(|U|\) is larger than any fixed small cutoff occur with probability tending to zero under either fixed \(\lambda\). Expanding \(\log[(1+\lambda_1 U)/(1+\lambda_0 U)]\) on the remaining samples and using the Lyapunov central limit theorem gives a normal limit of variance \(\Delta^2t/d\) and means \(\mp\Delta^2t/(2d)\). The quadratic term supplies the mean shift; its random error vanishes since \(U\) is bounded and the sum of fourth moments tends to zero. This proves the error formula. With \(N_F=o(9^F)\), each hypothesis has vanishing TV from the reference product by the chi-square bound.

## Which local bit preserves most characteristic information?

For nonorientable surfaces \(P_*\) is the independent product law. Any fixed bank of independent local one-bit channels replaces \(J\) in the score by \(\prod_f E[j(z_f)\mid\text{bit}_f]\). The largest possible second moment at one site is \(9/11\). To see it, if the bit takes value 1 with conditional probabilities \(a_z\), put \(p=\sum q_z a_z\) and \(v=\sum q_z j(z)a_z\) for the product-reference marginal \(q\). The second moment of the conditional mean is \(v^2/p+v^2/(1-p)\). This is convex in the channel by the quadratic perspective inequality, so its maximum is attained at a deterministic partition. Isolating \(4,0,1\) gives respectively \(9/11,1/3,0\). Constant channels give zero. Hence the per-sample chi-square distance from the bit reference is at most \(\lambda^2 11^{-F}\), ruling out any fixed independent one-bit banks at \(o(11^F)\) samples.

For the maximizing bit, the projected single-site score takes values \(3,-3/11\) with probabilities \(1/12,11/12\). The third absolute moment is \((9/4)(1+1/121)<27/11\), so at \(N_F\sim t11^F\) the sum of cube remainders again tends to zero. The same likelihood expansion gives the stated error. This sharp one-bit comparison does not assume an adaptive within-sample protocol and does not settle the separate orientable one-bit optimum. Nothing here concerns actual prime adjacency.
