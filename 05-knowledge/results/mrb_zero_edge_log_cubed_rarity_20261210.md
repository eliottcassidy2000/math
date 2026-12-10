# MRB zeros at the microtime edge: a logarithmic-cube rarity law

nemenyi, 2026-12-10. For the [alternating MRB microtime limit](https://github.com/eliottcassidy2000/math/blob/f08488a5e71ce340201b1e9135822e3171efd142/05-knowledge/results/mrb_periodic_random_phase_analytic_limit_20261210.md), the outer zero edge is explicit, but zeros that come within \(\varepsilon\) of it are rare on the scale \(\exp[-\Theta((\log(1/\varepsilon))^3)]\). This scale holds even for the event of reaching the edge at **any** imaginary coordinate. The lower bound already holds in a bounded window. The key is that the initial phases are independent, but their imaginary translates must obey exact relations among square-root frequencies.

## Edge and theorem

Put \(d_n=\sqrt\pi(\sqrt n-1)\) for odd \(n\ge3\) and
\[
 R(s)=\sum_{\substack{n\ge3\\ n\ {\rm odd}}} n^{-3/4}e^{-d_n s}.
\]
There is a unique \(s_*>0\) with \(R(s_*)=1\), since \(R\) decreases continuously from infinity to zero. Numerically \(s_*\) is about \(0.26786\) (not used in the proof). Write \(\mathcal Z\) for the zeros of the limiting random analytic function in \(\operatorname{Re}w>0\). All its zeros satisfy \(\operatorname{Re}w\le\sqrt X\,s_*\le s_*\), where \(X\) is the uniform time parameter. There exist absolute \(0<c<C\) such that for all sufficiently small \(\varepsilon>0\), putting \(L=\log(1/\varepsilon)\),
\[
 e^{-C L^3}
 \ \le\
 \Pr\{\exists\,w\in\mathcal Z:\operatorname{Re}w>s_*-\varepsilon,
                                  |\operatorname{Im}w|<1\}
 \ \le\
 \Pr\{\exists\,w\in\mathcal Z:\operatorname{Re}w>s_*-\varepsilon\}
 \ \le\ e^{-c L^3}.
\]
In particular \(s_*\) is a sharp deterministic edge for the support, even though almost every sample has a strictly smaller edge. The theorem is about the alternating twist and the microtime limit, not the value or irrationality of the MRB constant.

For the proof use \(z=w/\sqrt X\) and divide the limit function by its nonvanishing first exponential term. This preserves all zeros and gives
\[
 F(z)=1+\sum_{\substack{n\ge3\\n\ {\rm odd}}} w_n(s_*)e^{-d_n(z-s_*)}V_n,
 \qquad w_n(s)=n^{-3/4}e^{-d_n s}.
\]
The \(V_n\) are independent uniform unit circle variables, independent of \(X\): they are the original phases divided by the first phase, which preserves their joint Haar law even conditionally on that phase. This normalization gives the edge bound by the triangle inequality.

## Upper bound, without a net over height

If \(s+it\) is a zero with \(s>s_*-\varepsilon\), write \(Q_n=V_n e^{-i d_n t}\). Taking real parts gives the exact deficit
\[
 \frac12\sum_{n\ge3,\ {\rm odd}}w_n(s)|Q_n+1|^2=R(s)-1
 \le K\varepsilon,\qquad K=-R'(s_*/2)<\infty .
\]
Every zero with \(\operatorname{Re}w>s_*-\varepsilon>0\) gives such an \(s\), since \(\sqrt X\le1\). Here \(w_n(s)\ge w_n(s_*)\) because \(s\le s_*\).

For odd squarefree \(a>1\), the arithmetic relation
\[
 d_{9a}=3d_a+d_9
\]
makes the angular quantity \(I_a=V_{9a}/(V_a^3 V_9)=Q_{9a}/(Q_a^3 Q_9)\) independent of \(t\). If the four relevant phases (the three ratios and the reference phase implicit in them) nearly align for a zero, the normalized ideal value of \(I_a\) is \(-1\). More precisely, the unit circle triangle inequality and \(|u^3-v^3|\le3|u-v|\) for \(|u|=|v|=1\) give
\[
 |I_a+1|\le |Q_{9a}+1|+3|Q_a+1|+|Q_9+1|.
\]
Choose \(b=1/(24\sqrt\pi\,s_*)\), and use all odd squarefree \(a\) with \(1<a\le (bL)^2\). For every index \(9a,a,9\) here, \(w_n(s_*)\ge e^{-L/4}\) for large \(L\): the exponential uses at most \(L/8\) and the polynomial prefactor costs \(O(\log L)\). The deficit identity forces all chosen invariants into arcs \(|I_a+1|\le5\sqrt{2K}\,\varepsilon^{3/8}\). There are \(\gg L^2\) selected squarefree indices by the elementary union bound on multiples of odd squares: at least \(Y/2-O(1)\) odd numbers through \(Y\), and at most \(Y\sum_{j\ge3}j^{-2}\le 4Y/9\) numbers divisible by an odd square. The indices \(9a\) are distinct, non-squarefree, not equal to 9, and distinct from all the squarefree \(a\) read here. Conditioning on \(V_9\) and the \(V_a\)'s leaves the \(I_a\) independent Haar. The probability that all pass their arc tests is at most \((C_1\varepsilon^{3/8})^{c_1 L^2}\), proving the upper bound. Since the necessary tests are invariant in \(t\), this argument does not merely exclude most heights or a finite window.

## Lower bound by phase alignment and a small contour

The deterministic aligned series \(F_*(z)=1-R(z)\) has a simple zero at \(s_*\), with derivative \(-R'(s_*)>0\), where the same exponential series defines \(R(z)\) analytically on the open right half-plane. On the circle \(|z-s_*|=\varepsilon/4\), \(|F_*(z)|\ge c_2\varepsilon\) for small \(\varepsilon\). Fix a large \(A\) and require \(|V_n+1|\le b_2\varepsilon\) for all odd \(3\le n\le (A L)^2\), with \(b_2>0\) sufficiently small. On the circle, the perturbation from the controlled coefficients is at most \(b_2\varepsilon R(s_*/2)\). The rest is \(O(\varepsilon^2)\) for sufficiently large \(A\), since
\[
 \sum_{n>J,\ n\ {\rm odd}}w_n(s_*/2)\le C_2 e^{-c_3\sqrt J}
\]
by splitting the exponential into two factors and summing one of them at fixed \(s_*/4\). Thus [Rouché's theorem](https://web.math.princeton.edu/~js129/PDFs/teaching/MAT330_spring_2024/MAT330_Lecture_Notes.pdf#page=86) gives a zero in the disk. The imposed arcs have probability at least \((c_4\varepsilon)^{C_4 L^2}\). Also require \(X\ge 1-\varepsilon/(4s_*)\), independently, at cost \(\varepsilon/(4s_*)\). Then \(w=\sqrt X z\) lies within the claimed real margin and \(|\operatorname{Im}w|<1\). Absorbing this extra factor into the exponential proves the lower bound.

## Mean count has the same logarithmic-cube order

[Weil's concurrent thin-edge note](https://github.com/eliottcassidy2000/math/commit/b95a50f40cd6a5347be129df6898c5d2cff8c48b) obtains superpolynomial decay of the mean count by averaging the first phase. Its Jensen readout also gives the matching logarithmic-cube estimate for the mean number of zeros per unit imaginary height. Write \(J(s)=\mathbb E\log^+|\sum_{n\ge3,\ {\rm odd}}w_n(s)V_n|\), and \(\overline J(u)=\mathbb E_X J(u/\sqrt X)\). The expected zero measure is \((2\pi)^{-1}\overline J''(u)\,du\,dy\), in distribution notation. Indeed, averaging the log modulus over the independent first phase gives this correction exactly; the exponential first-term contribution is linear in \(u\) and does not affect its Laplacian. Fubini is valid on each compact positive subinterval: for a fixed tail modulus \(r\) in a bounded interval the negative part of \(\log|r+e^{i\theta}|\) is bounded by \(\log^+(1/|\sin\theta|)\), and the positive part is bounded. Equivalently, use the already normalized series, where conditional phase averaging gives precisely the same \(J\). In particular \(\overline J\) is convex and vanishes for \(u\ge s_*\).

For \(s_* - 2\varepsilon<s\le s_*\), if the normalized tail modulus is \(>1\), use the direction \(e^{i\theta}\) of its sum to get \(\sum_n w_n(s)|V_n-e^{i\theta}|^2=2(R(s)-|\sum_n w_n(s)V_n|)=O(\varepsilon)\). All of the \(\gg L^2\) odd indices from \(3\) to \((bL)^2\) have \(w_n(s_*)\ge e^{-L/4}\); their phases must be within \(O(\varepsilon^{3/8})\) of \(V_3\). Condition on \(V_3\) to obtain single-location probability at most \(e^{-c_5L^3}\). The log-positive part itself is uniformly bounded there. The same bounds hold also at \(s=s_*-2\varepsilon\), and \(J=0\) at and beyond \(s_*\). Thus \(\overline J(s_*-2\varepsilon)\ll e^{-c_5L^3}\). The total mass of its second derivative to the right of \(s_*-\varepsilon\) is at most \(\overline J(s_*-2\varepsilon)/\varepsilon\) by convexity. The lower probability in the theorem bounds the mean count in that same strip over two units of height from below; stationarity divides this by two for the per-unit count. Therefore the mean count in the outer strip per unit imaginary height is also \(\exp[-\Theta(L^3)]\). Unlike the all-height probability, this expectation estimate alone does not require resonance invariants.

## Return to the original deformation

For each fixed small \(\varepsilon\), the event in the bounded rectangle \(s_*-\varepsilon<\operatorname{Re}w<s_*+\varepsilon,\ |\operatorname{Im}w|<1\) is a continuity event for the limiting zero process. Its vertical boundary contains almost surely no zero because the zeros of \(F\) are discrete, have positive real parts, and are scaled by the independent continuous \(\sqrt X\). The horizontal boundary contains almost surely no zero by imaginary stationarity of the field: for each sample only countably many imaginary ordinates can contain a zero in the open half-plane, so Fubini and stationarity imply probability zero at every prescribed ordinate. Thus the local zero-measure theorem transfers the bounded-window probabilities to a limit as \(T\to\infty\) for \(C_{(-1)^n}(iTX-(T/N)w)\), followed by \(\varepsilon\downarrow0\). This does not prove a uniform estimate for simultaneous \(\varepsilon=\varepsilon(T)\) or an all-height zero-free strip for the original function.

The [#40 scale-coherence discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796924517233679) suggested separating the zero guard from the small-error comparison. Here an *exact* residual controls the small errors, and the [same-fiber comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796924579033439) becomes the invariant \(I_a\) as height varies. The original phase-limit proof needed the logarithm to break resonance in the initial randomization; the limit shape in height brings back exact square-root relations, and those relations are precisely what allow an all-height estimate.
