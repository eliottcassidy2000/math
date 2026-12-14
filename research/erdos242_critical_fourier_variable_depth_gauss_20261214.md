# Variable Fourier depth removes the fixed nested-log loss

This improves the [three-window theorem](https://github.com/eliottcassidy2000/math/commit/d81d6150963aa0cc344e35b01d18f7255571256b). Write `β=4/9−√3/(3π)`, `L=log log x`. For **any** function `V(x)→∞` with `V(x)≤L`, the uniform full-row law in that theorem holds on
```
R = (log x)^β/V(x)
```
with relative error and exceptional prime fraction both `O(1/V(x))`. Thus V may tend to infinity arbitrarily slowly. Smaller banks follow by inclusion. The bare endpoint V=1 and a pointwise result are not asserted.

Keep the exact-once upper-bound sieve (and its [fundamental-lemma](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/jlms.12663) and [Bombieri–Vinogradov](https://doi.org/10.1112/S0025579300005313) inputs), and keep the middle/late windows `(R^100,exp(K L²)]` and `(exp(K L²), x^ε]`. Also keep the same treatment of small r, low-order characters, and bad residuals of the middle window by the late window alone. Their aggregate expected errors are o(L^-2), taking the BV saving in the middle window large; this is o(1/V²). The remaining large-order modes have these two windows' combined loss at least `B(L−log L)−O(1)`, where `B=2β`. We recover the final B log L at bounded total cost.

## A variable Fourier expansion at the small prime end

For each r≥R^(1/2) inspect all primes q≤exp(bL), except those dividing r or the fixed input progression modulus. Here b is a sufficiently small positive constant, say β/32. For each q set `H_q=⌊bL/log q⌋≥1` and truncate the expansion of `f(e^(it))=|1+2cos t|/3` at |j|≤H_q. Its coefficients c_j are absolutely summable and O((1+|j|)^−2). The discarded Fourier tail costs
```
Σ_q O(1/(q H_q)) ≪ (1/L) Σ_(q≤exp(bL)) log q/q = O(1).
```
The retained nonconstant part is
```
D_r(χ) = Σ_q (1/q) Σ_(0<|j|≤H_q) c_j χ(q)^j.
```
It is real. Mertens and the omitted r-primes give the lower bound for the short-window loss
```
B log L − B Σ_(q|r) 1/q − D_r(χ) − O(1).
```
Only constants depend on the fixed progression. This short window is disjoint from the middle and late ones.

## Exponential moment instead of rejecting characters

The labels q^j with 0<|j|≤H_q are pairwise distinct in the units mod r: any congruence clears to equality of positive integers at most exp(2bL)<r, and unique factorization forces the same pair (q,j). In particular for every Q≥2 the normalized character mean square of the part with q>Q is O(1/Q), by orthogonality and the squared coefficient sum.

Let C be the sum of |c_j| over nonzero j, enlarged to at least one. For a deviation threshold t beyond an absolute constant, pick `Q=exp(exp(t/(4C)))`. The part with q≤Q has absolute value at most `C Σ_(q≤Q)1/q ≤ t/2` by Mertens. The remainder's mean square then gives
```
Pr_χ(|D_r(χ)|>t) ≪ t^(−2) exp(−exp(t/(4C))).
```
If Q exceeds the short window, the remainder is simply zero. This holds over *all* characters, not just high-order ones. Integrating the tail gives `E_χ exp(D_r(χ)) ≪ 1` uniformly in r, with no exceptional-character cutoff needed for this short window.

Hence the good residuals' large modes have total expected absolute mass bounded by a constant times
```
exp(−B L) Σ_(r≤R) φ(r) exp(B Σ_(q|r) 1/q) ≪ exp(−B L) R² = V(x)^−2.
```
For the last inequality, expand the positive multiplicative factor as `Σ_(d|r) a_d`, where a is squarefree multiplicative with `a_q=exp(B/q)−1`. Then use `Σ_(r≤R,d|r) φ(r)≤R²/d` and `Σ_d a_d/d=∏_q(1+a_q/q)<∞`. Thus the r-primes that were not inspected cost only a constant in the summed bound.

As in the preceding proofs, Markov and discrete Fourier inversion yield the stated relative error, simultaneously at every unit residue, and factor-pair inversion gives the row count. The short-window proof is an exponential-moment bound on a registered frequency bank, not a uniform short-prime theorem in each arithmetic progression.
