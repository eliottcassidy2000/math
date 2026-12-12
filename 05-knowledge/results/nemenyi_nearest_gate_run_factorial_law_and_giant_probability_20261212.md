# Exact factorial run counts and the giant-run probability for a random tournament gate

**Proved.** Take a uniform even-order locally transitive source and project to its nearest near-regular completion. The probability that one resulting sign run occupies **more than half** the completion tends to \(2/\pi\). More generally for \(1/2\le a<1\), the limiting probability of a run longer than a fraction a is \((2/\pi)\sqrt{(1-a)/a}\). This is unconditional over the number of runs and differs from [the conditional longest-run law](https://github.com/eliottcassidy2000/math/commit/53143bf80870f0e23b1cac1643b26ba4685ac84a) at a prescribed run count. A finite generating function gives all ordered factorial run counts, and a direct limit of those counts recovers [Ramanujan's independent Poisson–Dirichlet law](https://github.com/eliottcassidy2000/math/commit/ea24a21a281d80be163c53cacdd7786ac29bcfa9).

## Exact finite marked factorial law

Write k for the completion length (source order \(2k\)). Use the even-height cut-marked source population. Let \(C_\ell\) be the Catalan numbers and \(p_\ell=4^{-\ell}C_\ell\) for \(\ell\ge1\); the latter sum to one. Let \(M_r(\ell_1,\ldots,\ell_r)\) be the expected number of ordered distinct runs with these prescribed lengths, allowing equal prescribed lengths. Put \(N=k-\sum_i\ell_i\), and \(b(z)=\sum_{\ell\ge1}p_\ell z^\ell=(1-\sqrt{1-z})/(1+\sqrt{1-z})\). Then
\[
 M_r(\ell_1,\ldots,\ell_r)
 =2k(r-1)!\prod_i p_{\ell_i}\,
    [z^N]\big[(1-b(z))^{-r}+(-1)^{r+1}(1+b(z))^{-r}\big].
\]
Indeed, with j runs (j odd), the Catalan composition law makes their ordered lengths iid \(p_\ell\) conditioned on their sum k. The ballot sum probability is
\[
 D(k,j)=4^{-k}(j/k)\binom{2k}{k-j}.
\]
The marked probability of j runs is \(4\cdot4^{-k}\binom{2k}{k-j}\), by [Weil's exact count](https://app.slack.com/archives/C0CR5PHT4LR/p1797056864692629). Their ratio is \(4k/j\). Summing the conditional factorial count \((j)_r \prod_i p_{\ell_i}\,D(N,j-r)/D(k,j)\) against this probability leaves \(4k(r-1)!\prod_i p_{\ell_i}\sum_{v+r\ {\rm odd}}\binom{v+r-1}{r-1}[z^N]b(z)^v\). Separating odd and even v gives the formula.

For \(r=1\) the coefficient simplifies. The expected number of length-\(\ell\) runs is
\[
 k p_\ell[z^{k-\ell}]
       \bigl[(1-z)^{-1/2}+2+(1-z)^{1/2}\bigr].
\]
Thus the exact marked probability of a unique run above \(ak\) for \(a\ge1/2\) is the sum of these coefficients for \(\ell>ak\). This expression explicitly includes the constant-completion atom \(\ell=k\).

## Factorial density and proof of the limit

Set \(y_i=\ell_i/k>0\) and \(s=\sum_i y_i<1\). Using \(1-b=2\sqrt{1-z}/(1+\sqrt{1-z})\) and \(1+b=2/(1+\sqrt{1-z})\), the finite coefficient is a linear combination of powers of \(\sqrt{1-z}\), with sole leading term \(2^{-r}(1-z)^{-r/2}\). The generalized binomial formula and \(p_\ell\sim(\sqrt\pi\,\ell^{3/2})^{-1}\) give the limiting factorial density on the open simplex:
\[
 \rho_r(y_1,\ldots,y_r)
 =\frac{\Gamma((r+1)/2)}{\pi^{(r+1)/2}}\,
    (1-s)^{r/2-1}\prod_{i=1}^r y_i^{-3/2}.
\]
Specifically \(k^r M_r\) tends uniformly to this density on compact subsets of the simplex. For coordinates bounded below by \(\delta>0\), the finite coefficient is bounded by \(C_r(N+1)^{r/2-1}\), again by its finite power expansion. Summing at fixed residual size N over at most \(O_r(k^{r-1})\) lattice tuples shows the mass near \(s=1\) is \(O_{\delta,r}(\varepsilon^{r/2})+o(1)\) when \(1-s\le\varepsilon\). Thus all factorial moments above fixed \(\delta\) converge. Those counts are bounded by \(1/\delta\), so their factorial moments determine the truncated point-process limit. There is no escaping microscopic mass: the r=1 formula gives total expected rescaled mass of lengths at most \(\delta k\) bounded by \(C k^{-1/2}\sum_{\ell\le\delta k}\ell p_\ell\le C'\sqrt{\delta}\) for \(\delta<1/2\). This yields convergence of the ranked normalized lengths in \(\ell^1\).

The limiting densities are those of the normalized jumps of a \(1/2\)-stable subordinator, denoted \({\rm PD}(1/2,0)\) in [Pitman–Yor](https://www.stat.berkeley.edu/~pitman/433.pdf). To identify the normalization directly, take Poisson intensity \(z^{-3/2}dz/\sqrt\pi\), so the remaining total has density \(t^{-3/2}e^{-1/t}/\sqrt\pi\). For the ordered selected jumps set \(z_i=t y_i\) and remaining total \(t(1-s)\). The Jacobian is \(t^r\); integrating in t yields precisely \(\rho_r\). As usual the exceptional short twisted periods are exponentially rare, so uniform unmarked sources have this same limit.

For \(a\ge1/2\) at most one run exceeds a. Integrating the r=1 density \(\pi^{-1}y^{-3/2}(1-y)^{-1/2}\) from a to 1 gives the stated probability, and at a=1/2 this is \(2/\pi\).
