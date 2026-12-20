# An exact convex-order rule for conditioning banks

The [variance gain](https://github.com/eliottcassidy2000/math/blob/30c0e0cb72bd2aa93e33a990e1064c76273f0f92/research/erdos-omission-conditional-information-variance-and-adaptive-budget.md) is the first possible distinction between two conditioning banks. There is a stronger comparison when their accumulated scores are ordered in convex order. Fix any two nonblind finite test reports. Let I(y) be their mutual information in the exact single-score model with denominator y. For fixed conditioning trees with bounded terminal score B and independent-limit law, the conditional information, up to O(X^(-1/2)), is
```
E_0 f_L(B),     f_L(b)=(1+b/L) I(L+b).
```
For all sufficiently large L this function is strictly convex on the common bounded score range. Hence mean-preserving spread of the accumulated conditioning score cannot hurt the entropy readout, even beyond its variance term. In particular a refinement of a bank's transcript gives a strict improvement at its first possible scale unless the new scores agree within every old transcript.

Proof. The fixed test reports have I(y)=C y^(-4)+O(y^(-5)) with C=J_p J_q/2>0, and this expansion may be differentiated termwise since the finite test law gives analyticity in 1/y near zero. Thus
```
f_L''(b)=[2I'(L+b)+(L+b)I''(L+b)]/L
        =12 C L^(-6)+O(L^(-7))
```
uniformly on a fixed bounded score bank. This proves convexity and also quantifies it. If a transcript C' refines C, then its score B' satisfies E_0[B'|C]=B: the probability derivative of a union of leaves is the sum of their derivatives, or directly the named outcome scores are averaged by the corresponding baseline probabilities. Conditional Jensen gives the comparison. The gain is at least the infimum of f'' divided by two times E_0 Var(B'|C), with an exponentially smaller error in the cutoff model. More generally the same comparison applies to any pair of bounded centered score laws in convex order, without needing a literal transcript refinement.

When variances tie, expand analytically to choose the first differing moment. Write I(y)=Σ_(j>=4)c_j y^(-j), c_4=C. If the two bounded score laws have identical moments through degree r−1 and differing r-th moments, their information difference has first coefficient
```
C (-1)^r binom(r+2,2) · Δ E_0[B^r] / L^(r+4).
```
Indeed the j=4 term is (1+B/L)^(-3); all j>4 can only see earlier moments at that order. For example if variances tie, the more negatively skewed bank wins at order L^(-7). This rule ranks fixed finite trees in the restricted incidence model; it does not optimize growing or cutoff-dependent banks.
