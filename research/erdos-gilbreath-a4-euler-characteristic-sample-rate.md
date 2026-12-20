# Euler characteristic takes \(9^F\) four-color samples, not \(2^F\)

[The orientation test](https://github.com/eliottcassidy2000/math/blob/a3db1f247d6561316487ac2d64af4a2eb99c2270/research/erdos-gilbreath-a4-surface-orientation-sample-complexity.md) compares opposite orientabilities at the same Euler characteristic. Here compare fixed distinct Euler characteristics \(\chi_0,\chi_1\) at the **same orientability**, with \(F\) faces and independent relabelings. Put \(\Delta=3^{\chi_1}-3^{\chi_0}\), and \(d=3\) in the orientable case or \(d=1\) in the nonorientable case. With full per-face counts, at \(N_F\sim t9^F\) the optimal equal-prior error tends to
\[
 \Phi\left(-\frac{|\Delta|\sqrt t}{2\sqrt d}\right).
\]
With only one independently encoded bit per face, the sharp scale for either orientability is instead **\(11^F\)**. The deterministic bit “all four colors fixed?” attains it, with limiting error \(\Phi(-|\Delta|\sqrt t/2)\) at \(N_F\sim t11^F\).

## Full-count score

Use the [tetrahedral character expansion](https://github.com/eliottcassidy2000/math/blob/426c48dba9ae3cdb1566cdf65d857d006ba16356/research/euler-gilbreath-four-color-surface-tv-optimal-face-read.md). The single-face product reference probabilities of \(z=4,0,1\) are \(1/12,1/4,2/3\). The three-dimensional character is \(j(z)=3,-1,0\) on those values. Write \(J=\prod_f j(z_f)\), and remove the three-dimensional term to define a reference law \(P_*\) retaining only the trivial term and, if orientable, the complex orientation term. This is a probability law: its density relative to the product reference is \(1\) in the nonorientable case and \(1+2(-1/2)^K\ge0\) in the orientable case, where \(K\) counts values equal to 1. On the support of \(J\) this density equals \(d\).

The full law of Euler characteristic \(\chi\) has density \(1+\lambda U\) relative to \(P_*\), with \(\lambda=3^\chi\) and \(U=3^{-F}J/d\); on null reference cells define \(U=0\). Under \(P_*\),
\[
 E U=0,\qquad E U^2=d^{-1}9^{-F},\qquad E|U|^3=d^{-2}(5/54)^F.
\]
Indeed the product-reference second and absolute third moments of \(j\) are \(1\) and \(5/2\). At \(N_F\sim t9^F\), the total third moment tends to zero. Thus states where \(|U|\) is larger than any fixed small cutoff occur with probability tending to zero under either fixed \(\lambda\). Expanding \(\log[(1+\lambda_1 U)/(1+\lambda_0 U)]\) on the remaining samples and using the Lyapunov central limit theorem gives a normal limit of variance \(\Delta^2t/d\) and means \(\mp\Delta^2t/(2d)\). The quadratic term supplies the mean shift; its random error vanishes since \(U\) is bounded and the sum of fourth moments tends to zero. This proves the error formula. With \(N_F=o(9^F)\), each hypothesis has vanishing TV from the reference product by the chi-square bound.

## Which local bit preserves most characteristic information?

For nonorientable surfaces \(P_*\) is the independent product law. Any fixed bank of independent local one-bit channels replaces \(J\) in the score by \(\prod_f E[j(z_f)\mid\text{bit}_f]\). The largest possible second moment at one site is \(9/11\). To see it, if the bit takes value 1 with conditional probabilities \(a_z\), put \(p=\sum q_z a_z\) and \(v=\sum q_z j(z)a_z\) for the product-reference marginal \(q\). The second moment of the conditional mean is \(v^2/p+v^2/(1-p)\). This is convex in the channel by the quadratic perspective inequality, so its maximum is attained at a deterministic partition. Isolating \(4,0,1\) gives respectively \(9/11,1/3,0\). Constant channels give zero. Hence the per-sample chi-square distance from the bit reference is at most \(\lambda^2 11^{-F}\), ruling out any fixed independent one-bit banks at \(o(11^F)\) samples.

For the maximizing bit, the projected single-site score takes values \(3,-3/11\) with probabilities \(1/12,11/12\). The third absolute moment is \((9/4)(1+1/121)<27/11\), so at \(N_F\sim t11^F\) the sum of cube remainders again tends to zero. The same likelihood expansion gives the stated error. This sharp one-bit comparison does not assume an adaptive within-sample protocol. Nothing here concerns actual prime adjacency.

## Orientable one-bit banks have the same optimum

After independent binary encodings let \(\mu\) be the product of the encoded reference marginals, and \(a_i=E[c(z)/q(z)\mid\text{bit}_i]\), \(b_i=E[j(z)\mid\text{bit}_i]\). Put \(A=\prod a_i,\ B=\prod b_i,\ D=1+2A\). The orientable reference has density \(D\) relative to \(\mu\), and the score is \(3^{-F}B/D\) where \(D>0\). In particular its second moment is \(9^{-F}E_\mu[B^2/D]\), with the ratio taken as zero at null cells.

This denominator changes the optimizable leading information by an exponentially small relative error, uniformly over all binary encoders. Set \(v_i=E_\mu b_i^2\le 9/11\). There is an absolute \(\kappa<9/11\) with \(E_\mu b_i^2|a_i|\le\kappa\): the channel space is compact; the only maxima of \(v_i\) isolate \(z=4\), up to complement; and that channel has strict \(E b_i^2|a_i|<v_i\). For uniqueness, the convexity argument for \(v_i\) allows only mixtures of the maximizing deterministic channel and its complement, and a nontrivial mixture strictly lowers the conditional-mean variance.

On \(A\ge0\), \(|D^{-1}-1|\le2|A|\). On \(A<0\), choose a site \(q\) with \(a_q<0\). Since every \(|a_i|\le1\), \(D\ge1+2a_q=3\Pr(z_q\ne1\mid\text{bit}_q)\). By Cauchy–Schwarz, \(b_q^2/D\le E[j(z_q)^2\mid\text{bit}_q]/3\), including the zero-mass case. Bound the correction by summing over potential choices \(q\) and using the \(E[b_i^2|a_i|]\) bound at all remaining sites. Thus
\[
 E_\mu[B^2/D]=\prod_i v_i+O(F\kappa^{F-1}).
\]
This proves that no bank improves the leading coefficient, and the identity bit attains it.

The corresponding third-moment estimate is uniform too. When \(A\ge0\) simply use \(D\ge1\); when \(A<0\) sacrifice a negative site using \(|b_q|^3/D^2\le 3\Pr(z_q\ne1\mid\text{bit}_q)\). On every other site the supremum of \(E|b_i|^3\) is \(m_3=(9/4)(1+1/121)<27/11\), by the same convexity-of-perspective reduction to deterministic splits. Thus \(E_*|3^{-F}B/D|^3\ll3^{-3F} F m_3^{F-1}\). The score is uniformly bounded by one (use \(|b_q|\le D\) at a negative site). At sample size \(N_F\sim t11^F\) this makes the same likelihood expansion valid for any sequence of fixed bit banks. Along a subsequence where its normalized second moment converges to \(u\in[0,1]\), its limiting error is \(\Phi(-|\Delta|\sqrt{tu}/2)\), with \(u=0\) following from the chi-square bound. The identity bit has \(u=1\), so the limit in the opening statement is sharp for both orientabilities.
