# Erdős #50: positive slope would require superpolynomial radical height

This is a necessary condition, not a solution of [Erdős #50](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/50.lean). It uses the full marked prime-band theorem of the [previous session](../pollock_erdos50_20261207/PRIME-STAR-TANGENTS.md), whose short-interval prime input is [Guth–Maynard](https://arxiv.org/html/2405.20552v2). In contrast to a cutoff on the largest prime, a polynomial cutoff on the *product* of selected primes cannot retain the full tangent.

Let \(Y=-\log(\varphi(n)/n)\) in its limiting prime model, with independent \(B_p\) of means \(1/p\) and jumps \(a_p=-\log(1-1/p)\). Suppose the limiting CDF has positive finite derivative \(\lambda\) at \(t>0\). Fix \(30/43<\beta<\alpha\le1\), and a bounded interval \(I\) of positive length. Let \(L=\log(1/h)\), \(\nu_\alpha\) be the head cutoff at \(h^{-\alpha}\), and \(D=\prod_{p\le h^{-\alpha}:B_p=1}p\) its squarefree address.

Conditional on the head landing in \(t+hI\), the selected prime exponents \(v=\log p/L\in(\beta,\alpha]\) converge to a Poisson point process \(\Xi\) with intensity \(dv/v\). To deduce the head version from the marked result, start with cutoff at \(1/h\), mark the subband \((\alpha,1]\) and condition on its being empty (limiting probability \(\alpha>0\)). The independence of Poisson counts in disjoint subbands gives the stated law. The raw head landing mass is \((\lambda|I|+o(1))h\). Counts on partitions and tightness of the total count imply convergence of the sum of the exponents, and of the minimum exponent on nonempty configurations: use mesh size \(\eta\), with sum approximation error at most \(\eta\#\Xi\), and then let \(\eta\) decrease. Define \(w=\sum_{v\in\Xi}v\) and \(m=\min\Xi\), with \(m=0\) on the empty event.

**Height theorem.** For every fixed \(M>0\),
\[
 \liminf_{h\downarrow0}\Pr(D>h^{-M}\mid \text{head lands})
 \ \ge\ \Pr(w>M)>0.
\]
This follows pointwise from \(\log D/L\ge\sum v\). If \(x=e^{-t}\) is a rational not equal to a finite Euler product, the lower bound improves to \(\Pr(w+m>M)\). More generally, the improvement is \(\Pr(w+m/\tau>M)\) whenever every finite Euler product \(u/d\) in lowest terms has \(|u/d-x|\ge c\,d^{-\tau}\) with fixed \(c,\tau>0\).

**Proof of the bonus.** Remove all \(k\) selected primes in the marked subband, with smallest exponent \(v_*\). Let \(P\) be their product and \(D_0=D/P\). The full head ratio differs from \(x\) by \(O_I(h)\). Removing one factor changes the ratio by at most \(1/p\), so the remaining ratio differs by at most \((C_I+k)h^{v_*}\), since \(v_*\le1\). Its reduced denominator is at most \(D_0\). The Diophantine lower bound forces \(D_0\ge(c/(C_I+k))^{1/\tau}h^{-v_*/\tau}\). For a rational \(A/B\) take \(c=1/B,\tau=1\); in fact one can multiply this lower bound for \(D_0\) by \(\gcd(D_0,\varphi(D_0))\). The remainder after stripping the band need not itself land in a microscopic window. Truncate \(k\) at any fixed value, take the limit using the strictly open threshold \(w+m/\tau>M\), and then remove the count truncation using tightness. No information about unmarked primes beyond the separation inequality is used.

**A lower bound on the number of distinct local addresses.** A finite head atom at \(D\) has probability
\[
 \frac{\prod_{p\le h^{-\alpha}}(1-1/p)}{\varphi(D)}
 \asymp_{t,\alpha,I}\frac{1}{D L}
\]
when it lands in the window: \(\varphi(D)/D\) is then bounded away from zero. Distinct squarefree labels really are distinct locations: cancel all common selected factors; the largest prime in the symmetric difference occurs in the denominator of one side and cannot be supplied by a smaller prime or its predecessor. The high-height subwindow mass is \(\gg_{M,t,I,\beta,\alpha}h\); each of its atoms weighs \(O(h^M/L)\). Hence for every \(M>0\) each such window contains \(\gg_{M,t,I,\beta,\alpha}L h^{1-M}\) distinct addresses of height greater than \(h^{-M}\). In particular the number needed grows faster than every fixed power of \(1/h\). A diagonal choice can require height \(h^{-M(h)}\) for some \(M(h)\to\infty\), still with weighted mass at least \(h^{1+o(1)}\): for each integer \(M\) take the threshold small enough to absorb its fixed lower mass constant by \(h^{1/M}\), and decrease the thresholds monotonically to zero.

The hypothesis of a positive derivative is essential. This does not prove one exists or rule one out: there can be superpolynomially many smooth squarefree inputs all with largest prime at most \(h^{-\alpha}\). It does rule out an entire strategy in which a census at polynomial totient input size is treated as an exhaustive sample of the flat tangent. The next useful test is a signed upper bound on the *collective* landing mass of these tall inputs in an arbitrary translated window, not another single-input bound.
