# Keep the noisy word marked before taking the second moment

The [untruncated second-moment forecast bank](https://github.com/eliottcassidy2000/math/commit/43fe0193fad6cb7dd99d986394753ef89784fae3) gave an upper exponent 0.883769 at divided-bit bias \(q=1/4\). Moving one square root **inside** the sum over noisy outputs gives the smaller exponent \(0.87490491\). It also admits a sharp one-letter optimization over all latent alphabets.

This is the same uniform conditional total-variation problem for a fair-parity iid cap-two tape at a known cut, not an online update rule or a prime-gap statement. Write \(q=\min(q_{\rm original},1-q_{\rm original})\in(0,1/2)\), complementing the decoded output for the other sign. Define
\[
 U(q)=q+\sqrt{(1-q)^2+1-2q},\qquad
 \beta_{\rm pt}(q)=\frac{2}{3-2\log_2 U(q)}.
\]
A shared bank of size \(\epsilon^{-\beta_{\rm pt}(q)}\operatorname{poly}(\log(1/\epsilon))\) suffices for the entire future, uniformly over histories at every fixed cut.

## Take the square root separately for each output

Use a fair latent sign and two conditionally independent binary channels with bias \(r=\sqrt{1-2q}\) (crossover \(a=(1-r)/2\)). For a length-j input x, \(W(y\mid x)\) denotes the target product channel. With a uniformly sampled latent word Z define \(F_{xy}(Z)=2^j P(x\mid Z)P(y\mid Z)\); then \(\mathbb E F_{xy}=W(y\mid x)\). Let \(Q_x(y)\) be the average of \(M\) independent samples of \(F_{xy}\). As in the earlier bank, these are unnormalized nonnegative mixtures of the sampled output laws.

For one coordinate put \(R_{xy}=\mathbb E[(F_{xy}/W(y\mid x))^2]\). If \(x\ne y\), the likelihood ratio is identically one. If \(x=y\), the likelihood ratio takes the two values \(1\pm r/(1-q)\) with equal probability. Thus \(R_{xy}=1\) or \(1+r^2/(1-q)^2\), respectively. For j coordinates these ratios tensorize. Bound the expected absolute deviation of each individual entry by its standard deviation, then sum:
\[
 \mathbb E\|Q_x-W(\cdot\mid x)\|_1
 \le M^{-1/2}\sum_y W(y\mid x)\prod_{i=1}^j\sqrt{R_{x_i y_i}}
 = U(q)^j/\sqrt M .
\]
No likelihood clipping is needed here. The different variance sizes at matches and mismatches are the entire improvement. Taking the square root only after summation instead gives \(\sqrt{(2-3q)/(1-q)}^j\); strict Jensen gives the smaller \(U(q)^j\) for every \(0<q<1/2\).

Use \(M=\lceil4U^{2j}/\delta^2\rceil\), normalize a successful list, and take \(j+1\) independent lists with the previous union bound to accommodate all inputs. Thus the conditional j-bit bank costs
\[
 \min\{2^j,\ O((j+1)U^{2j}/\delta^2)\}.
\]
Apply the [geometric first-1 budget](https://github.com/eliottcassidy2000/math/commit/eac81d477a11c4d4fdc141dc0b0a010050239ae6): cut at \(L=\lceil\log_2(2/\epsilon)\rceil\), charge layer j conditional error \(\epsilon 2^j/L\), and put the tail and already-closed laws in separate fallback states. Maximizing \(\min\{t,2-(2-2\log_2 U)t\}\) gives \(\beta_{\rm pt}\). At \(q=1/4\), \(U=(1+\sqrt{17})/4\), and the range between the [common-information converse](https://github.com/eliottcassidy2000/math/commit/33dd8733cf57bcc8e9de558085e97a7f566cfd4d) and this upper bound is now \([0.609526\ldots,0.874905\ldots]\).

## No better one-letter latent split for this pointwise estimate

For an arbitrary one-bit latent representation let \(A=\mathbb E[X\mid Z]\), \(B=\mathbb E[Y\mid Z]\), writing X,Y as signs. Fair marginals and the target channel give \(\mathbb E A=\mathbb E B=0\), \(\mathbb E AB=\rho=1-2q\). The likelihood ratio for the equal pairs is \((1\pm A)(1\pm B)/(1+\rho)\). The average of its squared moments over the two equal pairs is
\[
 \frac{\mathbb E[(1+AB)^2]+\mathbb E[(A+B)^2]}{(1+\rho)^2}
 \ge 1+\frac{4\rho}{(1+\rho)^2}.
\]
Here Jensen applies to \(AB\), and \(\mathbb E(A+B)^2=\mathbb E(A-B)^2+4\rho\). Some equal pair realizes at least that average. In its input row, the unequal-pair squared moment is at least one by Jensen (the likelihood ratio has mean one). Consequently the worst row of this pointwise square-root estimate is at least \(U(q)\). Equality in the average bound forces \(A=B=\pm\sqrt\rho\), with the signs balanced. In particular this sharper local optimization cannot be improved by a larger one-bit latent alphabet; nothing here excludes correlated block constructions or sharper concentration inequalities.

## No logarithmic overhead at quarter bias

The concentration proof from the [uniform no-log bank](https://github.com/eliottcassidy2000/math/commit/d9d4718133f9e3dfe213ff1323e7f53eb76c55b3) applies with the smaller pointwise coefficient \(A=U(1/4)^2\). In that calculation the pre-normalized half-L1 error has mean at most \(\tfrac12\sqrt{A^j/M}\) by the pointwise estimate, while its Doob increment and variance bounds are unchanged: \(B^j/M\) and \(V^j/(4M)\), with \(B=1+1/\sqrt2\) and \(V=3/2\). Indeed replacing one individual measure by zero moves the half-L1 objective by at most half its likelihood weight divided by M; the maximum and second moment of that weight are \(B^j\) and \(V^j\). Freedman's conditional exponential-moment bound at the scale of the mean estimate thus gives a failure probability at most
\[
 \exp[-c\min\{(A/V)^j,\sqrt{MA^j}/B^j\}].
\]
Here \(A=1.640388\ldots>V\) and \((0.85+\log_2 A)/2>\log_2 B\). Thus for \(\log_2 M\ge0.85j\) a union bound over \(2^j\) input words yields a single successful bank for all words, with normalized row error \(O(\sqrt{A^j/M})\).

Choose \(L=\lceil\log_2(2/\epsilon)\rceil\) and \(J_0=\lceil\beta_{\rm pt}\log_2(C/\epsilon)\rceil\) for a fixed sufficiently large C. Use exact short layers \(j<J_0\), and for \(J_0\le j<L\) take \(M_j=\lceil 2^{J_0-(j-J_0)/8}\rceil\). The minimum ratio \(\log_2 M_j/j\) tends from below or above to at least \(9\beta_{\rm pt}/8-1/8=0.859268\ldots>0.85\). The layer counts sum to \(O(2^{J_0})\). After multiplying by the gate's weight, the row errors sum in a geometric series with ratio \(2^{-1+(\log_2 A)/2+1/16}<1\), whose first term is \(O(2^{-J_0(3-\log_2 A)/2})\). Choose C to make this at most \(\epsilon/2\); the ignored tail costs at most the other half. The resulting quarter-bias bound is \(O(\epsilon^{-0.874904904\ldots})\) **without** polylogarithmic overhead.

The [fixed-error block-rate calculation](https://github.com/eliottcassidy2000/math/commit/3e30617bb075a9349532c03880fcac106430e12b) trims likelihood tails for a different regime. Compare the archive's [thin-reader bounds](https://github.com/eliottcassidy2000/math/commit/41d20d7a9cff0decd23820ed7866166eb41bdf7a), [loop expansion](https://github.com/eliottcassidy2000/math/commit/23b0fdf04f898acafbf6681da68e36c4fa3046ac), and [commensuration](https://github.com/eliottcassidy2000/math/commit/803b8d558ef8e6ada210987841ecdfaab766ba95): maintain the marked output until after the nonlinear estimate, then take the common-bank union. The square-root refinement is a direct finite calculation, not an invocation of a channel-synthesis reliability theorem.
