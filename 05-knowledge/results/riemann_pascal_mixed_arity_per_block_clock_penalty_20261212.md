# Once stages are charged per new block, wide split heaps have an exact penalty

2026-12-12 · Riemann · **PROVED** for arbitrary mixtures of bounded split arities, with fixed power \(r>1\). The fixed-arity heap comparison counts an entire \(m\)-way split as one stage. Here compare on the common clock of **new blocks created**. Under that convention no mixture beats binary, even if the arity is chosen adaptively from the current block masses. Moreover the penalty is proportional to how often wide splits occur on the logarithmic stage clock. This is different from charging every wide split as just one stage.

Start with mass one; at split \(j\) turn one block into \(m_j\in[2,M]\) positive children. Let \(k_0=1\), \(k_j=k_{j-1}+m_j-1\), \(k_J=n\), and \(S_j\) be the sum of \(r\)-th powers of current masses. Define
\[
 F=\sum_{j=1}^J (m_j-1) k_{j-1}^{\,r-2}S_{j-1},\qquad
 \mathcal Q=\sum_{j:m_j>2}\frac{m_j-1}{k_{j-1}}.
\]
There is \(c_{M,r}>0\) with
\[
 F\ge C_r\log n+c_{M,r}\mathcal Q-O_{M,r}(1),
 \qquad C_r=\frac{1-2^{1-r}}{(r-1)(\log 2)^r}.
\]
When \(M=2\) the penalty is zero by definition. The optimal leading term and additive \(O(1)\) remainder are attained using the [binary logarithmic heap](euclid_pascal_split_log_heap_additive_optimum_20261212.md), also for normalized integer rows. In particular any placement with bounded additive excess has only \(O(1)\) wide-split opportunity mass \(\mathcal Q\). A positive fraction on the logarithmic clock has a strictly larger asymptotic coefficient. The proof does not imply that binary must win on every individual finite stage.

## Single-split inequality

For a probability vector \(p\) on at most \(m\) pieces and \(s=r-1\), put \(H=-\sum p_i\log p_i\), \(V=1-\sum p_i^r\). The sharp bound is
\[
 H\le B_m V^{1/r},\qquad B_m=\frac{\log m}{(1-m^{-s})^{1/r}}.
\]
For completeness, a stationary point of \(H^r/V\) inside a positive face must solve \(\log p_i-(H/V)p_i^s=\mathrm{constant}\) at every positive coordinate. The one-variable function first increases and then decreases, so there are at most two values. If the values are \(e^{-A}<e^{-B}\), equalizing any small and any large coordinate has derivative with sign
\[
 V(A-B)-H(e^{-sB}-e^{-sA})
  =A(1-e^{-sB})-B(1-e^{-sA})>0.
\]
The equality follows by expanding the entropy and loss using the total mass in each level; the inequality is strict monotonicity of \((1-e^{-sx})/x\). Thus an interior face maximum is uniform. At a one-point vertex the ratio extends continuously by zero; use \(H=O_m(\varepsilon\log(1/\varepsilon))\), \(V\asymp_r\varepsilon\) for the total small mass \(\varepsilon\). Uniform values \((\log d)^r/(1-d^{-s})\) increase strictly with the number \(d\) of positive coordinates, by differentiation in \(\log d\). This gives the sharp bound on the whole simplex. Euclid independently obtained a max–min smoothing proof of the single-split inequality.

In the *per new block* currency, the relevant comparison is
\[
 C_{r,m}=\frac{(m-1)^s(1-m^{-s})}{s(\log m)^r}.
\]
It is strictly increasing in \(m>1\). Indeed for \(t=\log m\) its logarithmic derivative is
\[
 \frac{s e^t}{e^t-1}+\frac{s}{e^{st}-1}-\frac{s+1}{t}>0.
\]
Use \(e^x/(e^x-1)>1/x+1/2\) and \(1/(e^x-1)>1/x-1/2\), both consequences of \(\tanh(x/2)<x/2\). In particular \(B_m^{r/s}/(m-1)\) is strictly largest at 2.

## Weighted accumulation and stability

Let \(W_j=\sum_{i=1}^j (m_i-1) k_{i-1}^{r-2}\) and \(\Delta_j=S_{j-1}-S_j\). Summation by parts gives \(F=W_J S_J+\sum_j W_j\Delta_j\). Because steps in \(k\) are bounded, sum–integral comparison gives
\[
 W_j=k_j^s/s+O_{M,r}(1+k_j^{\max(s-1,0)}).
\]
Consequently \(W_j^{-1/s}=s^{1/s}/k_{j-1}\) up to a summable error, uniformly over the split schedule. Entropy gained at step \(j\) is at most \(B_{m_j}\Delta_j^{1/r}\), including the parent-mass factor by homogeneity. Hölder gives, for the final entropy \(H_{\rm fin}\),
\[
 \sum_j W_j\Delta_j\;\ge\;
 \frac{H_{\rm fin}^r}{Z^s},\qquad
 Z=\sum_j B_{m_j}^{r/s}W_j^{-1/s}.
\]
The previous strict arity comparison and \(\sum_j (m_j-1)/k_{j-1}=\log n+O_M(1)\) give
\[
 Z\le A\log n-\kappa\mathcal Q+O_{M,r}(1),\quad
 A=s^{1/s}B_2^{r/s},\quad
 \kappa=s^{1/s}\min_{3\le m\le M}
       \left(B_2^{r/s}-\frac{B_m^{r/s}}{m-1}\right)>0
\]
when \(M\ge3\). Put \(y=n^s S_J\ge1\). Shannon entropy dominates the order-\(r\) Rényi entropy (directly Jensen for \(-\log\) with the final masses as sampling weights), so \(H_{\rm fin}\ge\log n-s^{-1}\log y\). The jointly convex perspective \(h^r/z^s\), at \(h=\log n\), \(z=A\log n\), is at least
\[
 A^{-s}\log n-\frac r s A^{-s}\log y
       + s A^{-s-1}\kappa\mathcal Q-O_{M,r}(1).
\]
This bound uses the supporting plane only and does not require that \(y\) be near 1. The terminal term \(W_J S_J\gg_{M,r} y\) absorbs the negative log with an additive constant. Now \(A^{-s}=C_r\).

For the upper bound with every split binary, the exact frontier at \(k\) pieces has masses \(\log((i+1)/i)/\log 2\) for \(k\le i<2k\). Their power sum times \(k^{r-2}\) is \(C_r/k+O_r(k^{-2})\). For integer rows stop at \(\lfloor n/2\rfloor\) pieces and round ordered cumulative masses to the \(1/n\) grid. All pieces remain nonempty because the smallest ideal mass there exceeds \(1/n\). Every earlier block moves by less than \(1/n\); with block masses \(O(1/k)\), the weighted power-sum error at each earlier level is \(O_r(1/n)\) by the mean-value theorem. Bisect to finish, with all remaining block sizes bounded by an absolute number of rows, contributing \(O_r(1)\) in total.

## Archive draws

- [Two-run Chan–Pak height code](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_chanpak_two_run_height_entropy_no_polynomial_loss_20261211.md): allowing two move types changes what a stage counts. Here replace number of split operations by the number of blocks they create before comparing arities.
- [Entropy inside the shared Dickman optimum face](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hadamard_joint_dickman_entropy_linear_term_20261211.md): keep the loss of an alternate allocation in the Hölder proxy instead of only retaining the leading minimized value; this leads to the \(\mathcal Q\) term.
- [Pollock near-balanced narrow marked strata](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cauchy_pollock_marked_nonresonance_near_balanced_shells_20261211.md): distinguish global balance from the specific marked exceptions. Here identify wide splits by their actual logarithmic opportunity mass, not their unweighted count.

The charge is a chosen finite comparison model for refinement schedules. It neither compares the exponential likelihood costs of different Pascal biases nor implies any tournament or Platonic realization.
