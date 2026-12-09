# The regular reversal prefactor for all cycle lengths, uniformly

**PROVED.** This extends [Euler's involution prefactor](https://app.slack.com/archives/C0CR5PHT4LR/p1796855967309489) and [Shannon's conditional sampling law](https://app.slack.com/archives/C0CR5PHT4LR/p1796855987548539) to the [parallel-contact formula](slack_seminar_regular_converse_cycle_marks_20261209.md). It is about named marks, not Euler's separate centralizer quotient for unlabeled classes.

Let a specified reversing permutation have one fixed point and \(c\) cycles of length \(2h\), \(h\) odd. Write \(j=(h-1)/2\). As \(c\to\infty\), uniformly over positive odd \(h\) (which may vary with \(c\)), the fraction of all compatible tournaments that are regular is
\[
              (\exp(-1/(4h))+o(1))(\pi hc)^{-c/2}.
\]
Conditioned on regularity, the entire derived orientation of the \(h\) distinguishable contacts between every pair of cycle representatives tends to its uniform law in total variation. It is not just a statement about one contact or the marginal scores.

From the parallel-contact formula choose the receiving end of each contact independently and uniformly; write \(b_i\) for the number received by representative \(i\). Then with
\[
 g(m)=2^{-m-1}\binom{m}{\lfloor m/2\rfloor},\qquad
 m_i=b_i+j,\quad \mu=(hc-1)/2,\quad \delta_i=m_i-\mu,
\]
the exact regular fraction is \(\mathbb E W\) where \(W=\prod_i g(m_i)\). The degree correction \(j\) is crucial: without it the mean would be \(h(c-1)/2\), not \((hc-1)/2\). The \(c\) normalized imbalances sum to zero.

Put \(Z=(2\pi\mu)^{c/2}W\). Stirling gives, for positive \(m\),
\[
 \log g(m)=-\tfrac12\log(2\pi m)-\frac{1+2[m\ {\rm odd}]}{4m}
                  +O(m^{-2});
\]
the odd formula follows equally from \(g(2a+1)=g(2a+2)\). With the exception of probability at most \(2c\exp(-\Omega(\sqrt c))\), \(\max_i|\delta_i|\le\sqrt h\,c^{3/4}\), by Hoeffding on the \(h(c-1)\) contacts incident to each representative. On this event Taylor expansion gives, uniformly in \(h\),
\[
 \log Z=\frac{\sum_i\delta_i^2}{4\mu^2}
       -\frac{c+2\,\#\{i:m_i\text{ odd}\}}{4\mu}+o_{\mathbb P}(1).
\]
For the remainder use \(\max|\delta_i|/\mu=O(c^{-1/4}/\sqrt h)\), \(\sum\delta_i=0\), and \(\mathbb E\sum\delta_i^2=hc(c-1)/4\). The variance of that sum is \(O(h^2c^3)\): it expands into the constant term and products of two distinct signs of incident contacts, orthogonal unless the unordered sign pairs agree. Even parallel contacts share at most two endpoints, so their coefficients are uniformly bounded. Hence the first term is \(1/(4h)+o_{\mathbb P}(1)\). The modulo-two incidence matrix of the contact multigraph has image the even-weight hyperplane, by connectedness. The parity pattern of \(m_i\) is therefore uniform on a single affine XOR hyperplane, with \(c/2+O_{\mathbb P}(\sqrt c)\) odd scores. The second term is \(1/h+o_{\mathbb P}(1)\). In particular \(Z-\exp(-3/(4h))\to0\) in probability uniformly in \(h\).

Here is uniform integrability, to handle the very rare small scores. If \(B\) is an oriented incidence matrix of the contact multigraph and \(\varepsilon\) its independent signs, then \(\delta=B\varepsilon/2\) and \(BB^\top=h(cI-J)\). A standard Gaussian integration, followed by \(\cosh u\le \exp(u^2/2)\) in each contact, gives
\[
 \mathbb E\exp\!\left(t\frac{\|\delta\|^2}{hc^2}\right)
                    \le (1-t/(2c))^{-(c-1)/2},\qquad 0\le t<2c .
\]
For clarity, introduce a standard normal vector \(N\); the exponential on the left is its moment-generating average at \(\sqrt{2t/(hc^2)}\,\delta\). Then the sign average is at most \(\exp(t N^\top BB^\top N/(4hc^2))\). The claimed bound follows from the \(c-1\) nonzero eigenvalues. For \(t=O(1)\) it is bounded uniformly, and for \(t=O(\log c)\) it grows at most polynomially in \(c\).

When all \(m_i\ge\mu/2\), Taylor's upper bound with the cancelling linear term gives \(\log Z\le C + C\|\delta\|^2/(h^2c^2)\), with absolute \(C\). This uses the uniform central-binomial bound \(\log(g(m)\sqrt{2\pi m})=O(1/m)\). On the full space replace the coefficient of \(\|\delta\|^2/(h^2c^2)\) by \(C(1+\log(hc))\): for an offending \(m_i<\mu/2\) the summand costs at most \(C\log(hc)\) even after adding back the linear term, and \(\delta_i^2/(h^2c^2)\) is bounded below. Since \((1+\log(hc))/h=O(1+\log c)\), Cauchy–Schwarz and the displayed moment estimate discard the atypical event at polynomial cost against its exponentially decaying probability. On the typical event the fixed-\(t\) bound supplies a uniform \(L^2\) bound. Thus \(Z-\exp(-3/(4h))\to0\) in \(L^1\), uniformly over \(h\).

Finally \((2\pi\mu)^{-c/2}/(\pi hc)^{-c/2}=(1-1/(hc))^{-c/2}=\exp(1/(2h))+o(1)\), uniformly, so the stated prefactor follows. For the conditional contact assignment, the density relative to the uniform one is \(W/\mathbb EW\), since the remaining signs and internal choices have exactly that conditional chance of balance. The \(L^1\) limit with a uniformly positive normalizer gives the total variation result. The contact geometry is asymptotically preserved even though conditioning on regularity at the original vertices is extremely rare.
