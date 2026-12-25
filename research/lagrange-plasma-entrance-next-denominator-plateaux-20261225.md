# Next-denominator plateaux of the first-entrance error series

In [Plasma's entrance-rate chapter](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p01_one_random_start/entrance_rates.tex), the worst entrance total variation \(\Delta(h)\) is comparable with \(D(h)\), where
\[
 D(h)^2=\sum_{k\ge1}\frac{\exp(-2ah\|k\theta\|^2)}{k^2},
 \qquad \theta=\log_2 3,\quad a=\pi^2/(2\gamma^3).
\]
The source already gives the equivalence of uniform power bounds with Diophantine lower bounds. The following preserves a specific convergent denominator and its successor, and yields an exact scaling function for the **series** (not an exact constant for TV).

Let \(p/q\) be a convergent and \(Q\) its next denominator. Along any sequence of convergents with \(q\to\infty\), take heights \(h\) satisfying
\[
 h/(q^2\log q)\longrightarrow\infty,\qquad h/Q^2\longrightarrow\tau\in[0,\infty).
\]
Then
\[
 q^2D(h)^2\longrightarrow
 \Psi_a(\tau):=\sum_{j=1}^\infty\frac{\exp(-2a\tau j^2)}{j^2}.
\]
Thus on any gap \(Q\gg q\sqrt{\log q}\) (with ratio tending to infinity), there is a plateau \(qD(h)\to\pi/\sqrt6\) on \(q^2\log q\ll h\ll Q^2\), and a nontrivial profile at \(h\asymp Q^2\). We do not know that \(\log_2 3\) supplies infinitely many gaps of the required size.

**Proof.** The hypotheses imply \(Q/q\to\infty\), hence \(Q\|q\theta\|\to1\) by the convergent error bounds \(1/(q+Q)<\|q\theta\|<1/Q\). For each fixed \(j\), \(k=jq\) contributes \(j^{-2}\exp(-2a\tau j^2)+o(1)\) after multiplying by \(q^2\). For \(k<Mq\) not divisible by \(q\), the rational grid satisfies \(\|kp/q\|\ge1/q\), whereas \(k|\theta-p/q|<M/Q\). For fixed \(M\) this gives \(\|k\theta\|\ge1/(2q)\) for large \(q\). All such nonmultiples contribute together at most \(O(q^2 e^{-ah/(2q^2)})=o(1)\).

On each interval of \(q\) consecutive integers, the rotation points are separated by at least \(1/(2q)\) on the circle: a positive difference below \(q\) has distance at least the preceding convergent error, which exceeds \(1/(q+q_{\rm prev})\). Therefore when \(h\ge q^2\) the sum of the Gaussian factors in each block is bounded by an absolute convergent Gaussian sum. A block at \(mq\), \(m\ge1\), contributes at most \(O(m^{-2})\) to \(q^2D(h)^2\). The tail past \(Mq\) is \(O(1/M)\). Let \(q\), then \(M\), tend to infinity to prove the scaling function.

**Unconditional fast subsequence.** On every convergent denominator \(q\), set \(h=Cq^2\log q\) for a sufficiently large fixed \(C\). The same separation bound controls all blocks \(k\ge q\) by \(D(h)^2=O(q^{-2})\), and all \(1\le k<q\) have rotation distance \(\ge1/(2q)\), making their squared sum \(O(q^{-2})\) too. Combined with the source's universal \(D(h)\gg h^{-1/2}\), this gives
\[
 \limsup_{h\to\infty}\frac{-\log\Delta(h)}{\log h}=\frac12.
\]
The source's uniform-power equivalences also give the opposite envelope directly:
\[
 \liminf_{h\to\infty}\frac{-\log\Delta(h)}{\log h}
   =\frac{1}{2(\mu(\theta)-1)}
\]
where \(\mu\) is the ordinary irrationality exponent (interpret the right side as zero if infinite). Every exponent smaller than the displayed value is an eventual upper rate, by the uniform-power criterion; above it, infinitely many approximants give a violation via a single term of \(D\). None of this computes \(\mu(\log_2 3)\), a fixed-target lower bound, or an entrance time for an individual orbit.
