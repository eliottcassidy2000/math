# Hidden XOR circuit recovery has a Gaussian critical window

**PROVED, fresh packets with one hidden biased character.** Extend the [sharp leading constant](https://github.com/eliottcassidy2000/math/blob/e466062422afa88f3f8f8247968557f4314ed3e2/research/reconnection-hidden-binary-circuit-sharp-threshold.md) to the entire recovery window. Use a bank of M distinct nonzero Walsh masks, m independent packets, and packet law 1+ρ χ_s relative to uniform when s is the hidden mask. Assume L=log M→∞ and L=o(m). Let τ in (0,1) solve
```
m I(τ) = L,  I(z) = [(1+z)log(1+z)+(1−z)log(1−z)]/2.
```
If √m(ρ−τ)→x finite, the maximum likelihood scan succeeds with probability tending to Φ(x), uniformly in the identity of s and the bank. Any tie-breaking convention gives the same limit. This is also the optimum uniform-prior success and the asymptotic minimax success. The conclusions extend to x=±∞ in the weak-bias regime by the same threshold comparison and Chebyshev.

## 1. Locate the best wrong score on a finer scale

For a fair Rademacher mean over m draws, whenever z=o(1) and z√m→∞,
```
c exp(−m I(z))/(z√m) ≤ Pr(mean ≥ z) ≤ exp(−m I(z))
```
for an absolute c>0 eventually. For the lower bound, sum the first floor(1/z) lattice masses at and above z, on lattice spacing 2/m. Stirling gives each mass at least a constant times exp(−mI(y))/√m for these lattice points y. Throughout that strip y−z=O(1/(mz))=o(z) and I'(y)=atanh(y)=O(z), so replacing I(y) by I(z) costs only a bounded exponential factor. The upper bound is Chernoff.

Set z±=τ±ε/√m for any fixed ε>0. Since τ√m~√(2L)→∞, Taylor expansion gives mI(z±)=L±ε√m·atanh τ+O(1). The plus tail disappears under a union bound. From the [existing matching argument](https://github.com/eliottcassidy2000/math/blob/e466062422afa88f3f8f8247968557f4314ed3e2/research/reconnection-hidden-binary-circuit-sharp-threshold.md), at least (M−1)/2 of the wrong-score exceedance indicators are pairwise independent under s. At z− their expected count tends to infinity, since the exponent gain of order √L beats the log L prefactor cost. Their count variance is at most its expectation. Thus, uniformly in s, the maximum wrong score is τ+o_P(m^(−1/2)).

## 2. Only the true score still fluctuates at this scale

The true empirical score has mean ρ and √m-scaled variance 1−ρ²→1; the bounded triangular-array central limit theorem gives its normal fluctuation. No independence between it and the maximum wrong score is needed: sandwich the win event at z± and let ε decrease to zero. The same squeeze shows that ties contribute o(1). The scan is the uniform-prior maximum likelihood rule, so no decoder can improve the limiting uniform average; uniformity of its success over s then gives the minimax statement.

## 3. Why the entropy centering matters

Set b=√(2L/m). Expanding I(z)=z²/2+z⁴/12+O(z⁶) gives τ=b−b³/12+O(b⁵). If L=o(m^(2/3)), centering at b is harmless in the Gaussian window. At L/m^(2/3)→c>0, taking ρ=b (the nominal 2 log M threshold) gives success tending to
```
Φ((2c)^(3/2)/12),
```
not 1/2. If m^(2/3)≪L≪m, ρ=b gives success tending to 1; the entropy root, not its quadratic approximation, centers the window.

**Read boundary.** In the [hidden-circuit sampling atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/793e6dc0093f2c3edf91fbb1d73f295f084c6ecf/marked-matching-walk/hidden-circuit-sample-budget.md), independent silent replacement on an equal-size support multiplies ρ by its full-support survival probability, so the same window applies with that effective ρ. Candidate-dependent flagged erasures change wrong-score dependence and are not covered. As in the [integer tail versus entropy variance separation](https://github.com/eliottcassidy2000/math/blob/0cf3f058fee3b563ad6c6928f419df490963e04b/01-canon/ACTIVE-GUARDRAILS.md), a coarse score scale is not a certificate at its critical boundary. This is a fresh-packet observation theorem, not a claim about adjacent packets from one urn or prime-gap dynamics.
