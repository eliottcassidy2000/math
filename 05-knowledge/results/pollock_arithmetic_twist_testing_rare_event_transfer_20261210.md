# Arithmetic Pollock twist testing at the model's vanishing-error scale

The two Pollock twists have [a model Bayes error of order $L^{-1/2}(\sqrt2/3)^{L/3}$](https://github.com/eliottcassidy2000/math/blob/9390362450e0546bf087d284a94883c7bff6a161/05-knowledge/results/pollock_twist_chernoff_common_word_20261210/README.md) and [a support-decoder survival tail of order $(5/9)^{L/3}$](https://app.slack.com/archives/C0CR5PHT4LR/p1796938279666369). Both now transfer **with relative error tending to zero** to actual finite-field words in logarithmic windows. Absolute total variation alone loses part of these windows because both target probabilities are exponentially small in word length.

Take eligible primes $p_0,p_1$ of opposite twists and $Q=\min(p_0,p_1)$. Use the observed vertical words at consecutive shifts, with a uniform field element conditional on the discriminants not vanishing. In equal-prior arithmetic testing, the optimal error divided by the model optimal error tends to one, uniformly as $Q\to\infty$ for
$$
 1\le L\le (0.22067362\ldots-\epsilon)\log_2 Q.
$$
For the model-language streaming decoder, the arithmetic survival tail divided by its model counterpart tends to one, under either true twist throughout
$$
 1\le L\le (0.22458835\ldots-\epsilon)\log_2 Q.
$$
The decoder here rules out a twist once its **model support** has no history for the observed prefix. A decoder that also knows the full finite-field word supports might stop earlier. None of these statements is about the integer representation conjecture.

## 1. A uniform square-root risk bound

Use the [arithmetic-group Plancherel bound](https://github.com/eliottcassidy2000/math/blob/2742ef0ee0a3a41c9bc1e19f0c101bf52208a74e/05-knowledge/results/pollock_vertical_word_total_variation_information_windows_20261210.md). For a twist $e$ the arithmetic central measure and ideal uniform-coset measure on $G_e$ have density difference $f_e$ with respect to uniform group measure $m_e$, and
$$
 \|f_e\|_{L^2(m_e)}\ll A,\qquad
 A=\frac{(L+1)18^{L/2}}{\sqrt Q}.
$$
The degree-one coset has index at most two; both central measures are supported there. For any word function $0\le F\le1$ pull it back as a class function. On this coset $m_e$ is a constant at most one times the ideal probability, so by Cauchy–Schwarz,
$$
 \big|E_{\rm arith,e}F-E_{\rm model,e}F\big|
 \ll A\,\big(E_{\rm model,e}F\big)^{1/2}.
$$
This is uniform even for functions chosen after seeing the two prime sizes; the variance bound uses only $F^2\le F$. In particular events assigned zero probability by the correct model never occur in the arithmetic law on this nonsingular domain.

For any deterministic or randomized classifier, use its probability of a wrong label in each twist as $F$. For its arithmetic and ideal risks $r',r$ with equal priors, the last bound and the concavity of the square root give $|r'-r|\ll A\sqrt r$. If $r=0$ then $r'=0$; otherwise divide by $\sqrt{r'}+\sqrt r\ge\sqrt r$ to get
$$
 |\sqrt{r'}-\sqrt r|\ll A.
$$
This single estimate applies to both the ideal-optimal classifier and the arithmetic-optimal classifier. Taking the infimum on each side gives $|\sqrt{B_{\rm arith}}-\sqrt{B_{\rm model}}|\ll A$ for the two optimal Bayes risks. Crucially, there is no need to assume their decision boundaries coincide. The model-optimal classifier itself attains the same relative fidelity on arithmetic samples.

Let $\gamma=\tfrac13\log_2(3/\sqrt2)$. Since $B_{\rm model}\asymp L^{-1/2}2^{-\gamma L}$, the required $A=o(\sqrt{B_{\rm model}})$ holds through $L\le((\log_2 18+\gamma)^{-1}-\epsilon)\log_2 Q$. This is the advertised $0.22067362\ldots$. For comparison, using an absolute TV error against $B_{\rm model}$ without its square root only gives $(\log_2 18+2\gamma)^{-1}=0.20436384\ldots$.

## 2. Support survival and a truncated arithmetic clock

The event of remaining undecided at length $L$ is the intersection of the two model supports, evaluated at the observed word. Euler's compatibility argument gives its model probability $\asymp (5/9)^{L/3}$ under either true twist. In brief, the differences between underlying first-sign histories are the all-one pattern or the three phases of 001. A periodic competitor imposes constraints only at its active third; its independent active triples survive with mean $(2/9+1+2/3+1/3)/4=5/9$. The constant-one competitor is contained in all periodic tests; the maximum single-phase probability and the union bound already give the required two-sided estimate. Set $\sigma=\tfrac13\log_2(9/5)$. Applying the same square-root inequality to this event gives relative fidelity whenever $A=o(2^{-\sigma L/2})$, proving the $0.22458835\ldots=(\log_2 18+\sigma)^{-1}$ window. The rule makes no erroneous declarations at any valid finite-field input, because the true twist's word history remains feasible.

For a single eligible prime $p$ of true twist $e$, take $T=\lfloor \log_2(p)/(\log_2 18+\sigma)\rfloor$. Condition on nonsingularity through $T$ and stop at time $T$ if still undecided. The expectation of this truncated arithmetic clock differs from the full model expectation by
$$
 O\big((1+\log p)\,p^{-\kappa}\big),
 \qquad \kappa=\frac{\sigma}{\log_2 18+\sigma}=0.06348340\ldots .
$$
Indeed sum the per-prefix absolute errors $\ll (j+1)18^{j/2}2^{-\sigma j/2}/\sqrt p$ up to $T-1$; the geometric sum is controlled by its last scale. Conditioning on nonsingularity through $T$ rather than just through $j$ changes each prefix probability by $O(T/p)$, since at most $O(T)$ inputs are deleted. The omitted model survival sum is $O(2^{-\sigma T})$. At the chosen $T$ these two leading errors balance. Thus the distinct model means reported by [Euler's rational clock calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796938298619079) are limits of arithmetic truncated means, without assuming that an untruncated finite-field clock has a finite expectation.

Like the symbol supports, the normalization on the finite arithmetic coset matters: it lets Plancherel compare the square root of a *decision risk*, not merely two full word distributions. This is useful when the first quantity of interest vanishes much faster than total variation.
