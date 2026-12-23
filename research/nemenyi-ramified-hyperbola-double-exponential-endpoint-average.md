# Ramified hyperbola limit: exact double-exponential tail constant via endpoint averaging

The [prime-power circle-phase law](nemenyi-prime-power-hyperbola-phase-limit-law.md) and [all fixed moment convergence](nemenyi-ramified-hyperbola-all-moment-convergence.md) suggest a different high-height tail than the independent prime SU2 traces. Here is a precise constant for the fixed-p limit law in terms of a convergent local endpoint average. It is not an independent-mode approximation.

Fix odd p and exponent parity ε. On the odd primes ℓ≠p choose independent Bernoulli inclusion flags with probabilities 2/(ℓ+2), and call the resulting random set S. For d positive odd p-unit, put
a_S(d)=∏_{ℓ^k||d} (k+1 if ℓ∈S, 2k+1 otherwise).
Let β be an independent uniform sign. Define the absolutely convergent circle waveform
[
F_{S,\beta,\epsilon}(\theta)=
2\sum_d \frac{a_S(d)}{d^2}\sum_{j\ge0}p^{-3j/2}
\operatorname{Re}(\gamma_{j,d} e^{i d p^j\theta}),
\quad
\gamma_{j,d}=\begin{cases}1&\epsilon-j\text{ even},\\
\epsilon_p\beta\chi_p(d)&\epsilon-j\text{ odd}.
\end{cases}
]
Here ε_p=1 or i as before. Set M(S,β,ε)=sup_θ|F(θ)| and
[
D_p=(1-1/2)^2(1-1/p)^2
\prod_{\ell\ne2,p}(1+2/\ell)(1-1/\ell)^2,
\qquad C_{p,\epsilon}=\frac{4D_p}{\pi^2}\mathbb E M(S,\beta,\epsilon).
]
This is a positive finite constant specified by a convergent Euler product and an endpoint expectation; it is approximable by finite d,j truncations uniformly in the flags. The limiting ramified hyperbola variable has
[
\log\mathbb E e^{tY_{p,\epsilon}}\sim C_{p,\epsilon}t\log^2 t,
\qquad
\lim_{u\to\infty}\frac{\log(-\log\Pr(Y_{p,\epsilon}>u))}{\sqrt u}
=1/\sqrt{C_{p,\epsilon}}.
]
This concerns first the e→∞ fixed-p model, then the tail u→∞, not uniform arithmetic large deviations.

## Endpoint averaging

In the earlier phase law, the signed squarefree p-unit family s has coefficients τ(sd²)/|s|d² = (τ(s)/|s|) a_S(d)/d², where S is the prime support of |s|. Its maximal positive value is
8τ(|s|)/(π²|s|) times M(S,β,ε), with β=ηχ(α_s). Each family is symmetric (all harmonics odd). Uniformly over S and signs, M is bounded above by 2Στ(d²)/d²/(1−p^−3/2) and below by √2, from its nonzero first Fourier coefficient and L2 norm. Absolute convergence gives equicontinuity of all F, so for every fixed relative endpoint loss θ0>0 a fixed positive fraction of the circle attains at least (1−θ0)M, uniformly over S and β.

The weighted squarefree sum has
[
\sum_{s\le N,\ s\text{ squarefree odd }p\text{-unit}}\frac{2^{\omega(s)}}s
\sim \tfrac12 D_p\log^2N.
]
Indeed its Dirichlet series is ζ(z)^2 times an Euler product absolutely convergent at z=1, with value D_p there. Convolving its absolutely 1/n-summable coefficients with the divisor sum and using Σ_{n≤N}τ(n)/n~½log²N proves the formula. Prescribing finitely many inclusion flags multiplies the leading term by the independent probabilities 2/(ℓ+2) or ℓ/(ℓ+2), directly from each local factor. Prescribing an admissible nonzero residue modulo p divides the leading term equally among the p−1 classes: each nonprincipal character twist has a factor L(z,χ)^2 in place of ζ(z)^2, and the remaining Euler product is absolutely convergent at one. The character-weighted divisor convolution has bounded harmonic partial sums by Dirichlet hyperbola (L(1,χ) converges), so its contribution is o(log²N), also with finitely prescribed flags.

Condition on δ,η in the phase law. If p≡3 mod4, exactly one of ±s is admissible for each positive |s|, and changing β to −β preserves M by θ→−θ. If p≡1 mod4, half the positive |s| are admissible and both signs contribute; among the admissible residue classes, χ(α_s) is equally ±1 (the fourth-power test on the square ratio s/s0). Thus in both cases the asymptotic signed-family endpoint sum up to |s|≤N is C_{p,ε} log²N, independent of δ,η. The local flag expectation follows first for finite truncations and then uniformly over discarded waveform tails using Στ(d²)/d²<∞.

## MGF and tail

Conditionally the squarefree families are independent and mean zero, with bounds M_s as above. For the family log-MGF use the upper bound min(t M_s, const·t² M_s²) (bounded symmetric variable, via the cosh inequality). Split at |s|≤t^(1+δ0). The head contributes at most (1+δ0)^2 C t log²t; tail is o(t log²t), since M_s≪τ(s)/s and the classical divisor-square mean estimate gives Σ_{s>N}τ(s)^2/s²≪N^−1 log³N. For the lower bound use |s|≤t^(1−δ0): each family's endpoint band has fixed positive measure, hence its log-MGF ≥(1−θ0)tM_s−O_{θ0}(1). There are at most O(t^(1−δ0)) such families, negligible beside t log²t. Let δ0,θ0→0; this proves the displayed asymptotic conditionally and therefore for the four-way mixture.

Chernoff with t=exp((1−δ0)√(u/C)) yields the lower bound on the double logarithm. For the reverse bound force every named family |s|≤exp((1+δ0)√(u/C)) into its relative endpoint band, choosing θ0 small enough. Conditional independence makes the probability at least exp(−O_{θ0}(N)); the unforced independent tail has variance o(1), hence with probability at least 1/2 is no worse than −1. The forced sum exceeds u+1 for large u. Let δ0→0. Both asymptotic claims follow.

Archive: [three-prime squarefree comparison budget](https://github.com/eliottcassidy2000/math/commit/45a36a313921b4dedafc649a900bfd1ebd602ba4), [independent Pollock Euler product tails](https://github.com/eliottcassidy2000/math/commit/445d4fe839700207b19d0fae6b4f0287be5e81), [smooth asymmetric Pollock Euler product law](https://github.com/eliottcassidy2000/math/commit/490e0f426119efeabe7cbd623f5f89645b1cbd2a). The divisor-weighted distribution of squarefree families supplies a new exact ramified endpoint constant, not a Fermat primality or Andrica proof.
