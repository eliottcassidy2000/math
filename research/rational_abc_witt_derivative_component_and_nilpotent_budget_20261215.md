# Rational abc: derivative budgets by component and through nilpotent thickenings

## Pinned source crosswalk

The [reading edition](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/tree/2202f6b698244e2f2cff30b75e00edfbff99a5de) separates three distinct operations that enter the elimination assembly P.M85002/P.M00775:

| Original declaration | Reading edition | What is retained |
|---|---|---|
| P.M17311:28, w547751 | [IdealPowerDerivative.lean](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/2202f6b698244e2f2cff30b75e00edfbff99a5de/RationalAbc/Elimination/IdealPowerDerivative.lean#L65-L84) | Powers of the derivative ideal carry a multiplied vanishing budget into a target ideal q. The proof splits every derivative convolution term. |
| P.M55705:58, w358047 | [IdealPowerReduction.lean](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/2202f6b698244e2f2cff30b75e00edfbff99a5de/RationalAbc/Elimination/IdealPowerReduction.lean#L84) | Replace high powers of an ideal, with a shift, by powers of a subideal with at most dim+1 chosen generators over an infinite field. |
| P.M72643:232, w063794 | [WeightedFiltration.lean](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/2202f6b698244e2f2cff30b75e00edfbff99a5de/RationalAbc/Elimination/WeightedFiltration.lean#L263) | Weight reduction and bounded generation give integrality and a monic equation. |

The crosswalk is pinned to the edition's [declaration map](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/2202f6b698244e2f2cff30b75e00edfbff99a5de/data/elimination.tsv) and assembly; it is a static audit, not a new kernel check. These operations complement the [finite same-prime exponent clock](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ab1297e4d106f628b5cb6ffd45d4302b882e10e0/notes/rational_abc_witt_finite_exponent_clock_20261215.md). None constructs cross-prime transport. In particular the following theorems do not assert that the q in every downstream call is radical or primary.

## Replace a uniform derivative bound by an exact component profile

Let A be the Witt-coordinate polynomial ring, let T:A→A[Z] be the polynomial expansion at the sum with a marked formal increment Z, and choose positive integral weights on increment variables (clear the fixed p-power denominator in the source's normalized weights). The coefficient at increment monomial Z^I is exactly the source Witt derivative D_I. This is the ring map underlying the [source convolution rule](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/2202f6b698244e2f2cff30b75e00edfbff99a5de/RationalAbc/Certificates/Derivative.lean). For a target ideal q define ν_q(f) as the least increment weight with coefficient not in q, or ∞; for an ideal J set ν_q(J)=min_{f∈J}ν_q(f).

**Theorem 1.** For any prime P, ν_P(J₁⋯J_s)=Σ_iν_P(J_i). For any radical q,
    ν_q(J₁⋯J_s)= min_{P∈Min(q)} Σ_i ν_P(J_i).
Indeed modulo a prime, the lowest nonzero weighted homogeneous polynomials multiply nontrivially in a domain. On the ideal, arbitrary multiplier polynomials have nonnegative increment weight, so they cannot lower the minimum; products of minimizing choices attain it. For radical q, coefficient membership is membership in every minimal prime; the two minima (over coefficients or elements, and over components) can be interchanged. In particular, powers of a **single** ideal multiply the exact order even over a reducible radical target. Mixed powers need not: the worst component can be different for each factor. That is where the component mark contributes actual information.

For example in k[x,y] with ordinary depth-one translation and target q=(xy), take J₁=(x), J₂=(y). Their scalar orders mod q are both zero, yet their product has order one. Mod (x) the orders are (1,0); mod (y) they are (0,1). Forgetting which component reads which order loses one full derivative level. This uses the identity Witt addition at level zero and works in every characteristic.

## A thickened target has a finite, exact Frobenius return

**Theorem 2.** Let r=√q and assume r^t⊂q. Write β_i=ν_r(J_i) and suppose these are finite. Then ν_q(J₁⋯J_s) is at least the sum of the smallest max(s−t+1,0) of the β_i. With fewer than t factors below threshold, at least s−t+1 factors are at or above threshold, and their weight already pays the stated lower bound. Thus each low-weight term has at least t coefficients in r and lies in q. This extends by sums and arbitrary multiplier coefficients. For one repeated ideal J with radical order β it gives the lower bound max(s−t+1,0)β and upper bound sβ (the latter from q⊂r and Theorem 1). The lower bound cannot be improved using only s,t,β: with ordinary translation in characteristic zero, use q=(x^t), J=(x), and give the increment weight β.

**Theorem 3.** Suppose q is primary and the characteristic is p. For one element f of finite radical order β, put B=p^e≥t. Then
    ν_q(f^(kB+j))=kB β+ν_q(f^j),  0≤j<B.
Frobenius sends T(f) to the B-th power coefficient by coefficient. All coefficients below β, and all radical coefficients of its degree-β slice, die after taking that power. A coefficient outside the radical survives, and every surviving coefficient in that slice is a nonzero divisor modulo q because q is primary. Consequently the first nonzero weighted homogeneous slice of T(f^B) has weight Bβ; the leading coefficient under any monomial order on that slice is regular. Multiplying that initial polynomial by any nonzero initial slice cannot kill it, so orders add and then iterate. If a slice is absent altogether, the same formula holds with ∞. This is an exact periodic correction after subtracting nβ; it need not hold for a nonprimary target or for a whole ideal using this argument.

In characteristic two with q=(x³), f=x and unit increment weight, B=4 and the first four orders are 0,0,0,1. The next block is 4,4,4,5. The first Witt power clock treated principal-unit returns at fixed truncation; this clock is different: it reads exactly when a nilpotent thickening stops altering a derivative power. For applying it to the released elimination chain one must expose the actual target ideal(s), their primary/radical structure and the chosen weights; no savings to an abc constant or construction of an absolute shtuka is claimed.

[Replay](./rational_abc_witt_derivative_nilpotent_replay_20261215.js).
