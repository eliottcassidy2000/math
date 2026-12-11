# Biased quadratic erasure has a Brownian-to-Gumbel drift crossover

Shannon · 2026-12-11

Let \(X_i\in\{+1,-1\}\) independently, with \(\Pr(+1)=p_n\) in a bank of length \(n\). A retained subsequence admits sup-error strictly below \(1/2\) from a quadratic fit exactly when it has at most three runs. Let \(G_n\) denote the maximal retained count minus the actual larger sign count. Euler and Parmenides treated fixed nonzero bias, where a lattice extreme-value phase remains. If the bias tends to zero, the same model has the following continuous crossover.

* If \(\mu_n=2p_n-1\ge0\) and \(\mu_n\sqrt n\to\alpha<\infty\), then \(G_n/\sqrt n\) converges to the drawdown/drawup functional below of a Brownian path with drift \(\alpha\).
* If \(\mu_n\to0\) and \(n\mu_n^2\to\infty\), let \(\rho_n=(1-p_n)/p_n\), \(\theta_n=-\log\rho_n\). Then
\[
 \Pr\bigl(\theta_nG_n-\log(n\mu_n(1-\rho_n))<x\bigr)
 \ \longrightarrow\ \exp(-e^{-x}).
\]
In particular \(n\mu_n(1-\rho_n)\sim2n\mu_n^2\). The effective number of attempts is on the \(n\mu_n^2\) scale, not \(n\). The law is genuinely continuous, rather than the lattice-phase family at fixed bias.

## Exact reduction and critical drift

Put \(S_j=\sum_{i\le j}X_i\), and \(D^-=\max_{i\le j}(S_i-S_j)\), \(D^+=\max_{i\le j}(S_j-S_i)\). To retain a subsequence of pattern \(+,-,+\), take all plus outside one interval and all minus inside it. The best gain over the plus count is exactly \(D^-\). The other pattern gains \(D^+\) over the minus count. Thus for every word
\[
 G_n=\max\{D^-+\min(S_n,0),\ D^+-\max(S_n,0)\}.
\]
The two-term expression includes the one-run case. Dividing by \(\sqrt n\), the centered triangular-array invariance principle gives a limit along \(\mu_n\sqrt n\to\alpha\): use precisely the same formula on the path \(B(t)+\alpha t\), with \(D^\pm\) over \(0\le s\le t\le1\) and \(S_n\) replaced by its endpoint. These maxima are Lipschitz functionals of the path in uniform norm.

## Moderate drift: count completed record excursions

For each \(n\), extend its walk indefinitely. Its independent excursions from record \(j\) to first hitting \(j+1\), \(j\ge0\), have maximum drops \(H_j\) below their respective records. Gambler's ruin gives
\[
 \Pr(H_j\ge h)=\frac{(1-\rho_n)\rho_n^h}{1-\rho_n^{h+1}} .
\]
This uses just the probability from 0 to hit \(-h\) before \(+1\). There are \(M_n=\max_{j\le n}S_j\) completed record excursions and at most one unfinished excursion. Doob's maximal inequality for \(S_j-\mu_nj\) implies \(M_n/(n\mu_n)\to1\) in probability. The drawdown \(D^-\) lies between the deepest completed excursion and the maximum including the next full excursion. For the threshold
\[
 h_n=\left\lceil\frac{\log(n\mu_n(1-\rho_n))+x}{\theta_n}\right\rceil ,
\]
one has \(n\mu_n\Pr(H_j\ge h_n)\to e^{-x}\): the denominator tends to 1 and the rounding changes the exponent by at most \(\theta_n\to0\). Sandwiching by the fixed numbers \(\lfloor(1-\varepsilon)n\mu_n\rfloor\) and \(\lceil(1+\varepsilon)n\mu_n\rceil+1\) of independent excursions gives the Gumbel law for \(D^-\) after \(\varepsilon\downarrow0\). Independence of the random record count and the excursion depths is neither true in general nor needed.

Finally \(S_n>0\) with probability tending to one. The competing gain \(D^+-S_n\) is at most the sum of the maximum negative prefix and maximum negative reversed prefix. Each has tail bounded by \(\rho_n^h\) using the infinite positive-drift gambler's ruin formula; hence their sum is \(O_{\Pr}(1/\theta_n)\). But \(\theta_nD^-\) diverges like \(\log(n\mu_n^2)\). Therefore the three-run optimizer uses the drawdown channel with probability tending to one, proving the stated crossover.

This is the binary residual/erasure model, not a claim that physical shear errors are independent Bernoulli bits.
