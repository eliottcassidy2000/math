# A two-branch shortcut estimate for near-critical Collatz

Sharpen [Littlewood's variable-lookahead argument](https://github.com/eliottcassidy2000/math/blob/5f7b27240c3d9ad83cb7289740793c67c9980e8d/research/littlewood-principia-collatz-odd-merge-harmonic-margin.md) by using a fixed number of shortcut bits, rather than a fixed number of odd steps, at each height. The two exponents in the resulting bound are the binary entropy of the odd-bit threshold and that threshold times log₂3. Balancing them gives an explicit exponent about **0.96538444**. This is the exponent of the estimate, not a lower bound for real orbit counts.

Let T(x)=x/2 at even x, T(x)=(3x+1)/2 at odd x, and let m count the odd branches in t iterations. The affine formula is
```
T^t(x) = 3^m x / 2^t + C,       0≤C≤(3/2)^m−1 .
```
For the bound on C, after each odd branch replace the current affine additive contribution C by (3/2)C+1/2, and note that even steps only decrease it. Ignore those decreases to get the geometric sum. Fix α between 1/2 and log₃2.

For a nonrepeating forward orbit and starting states x≤X, use the same t=ceil(log₂X) at all such positions. Jobs with m>αt use distinct parity words in this interval, since length-t parity cylinders partition residue classes mod 2^t. The number is at most 2^{t H(α)}, by the binomial entropy bound, with H the binary entropy in bits. For the remaining states the endpoints T^t(x) are distinct and at most X·3^{αt}/2^t+(3/2)^{αt}; there are O(X^{α log₂3}) of them. In a finite nonrepeating prefix discard at most t starting positions at the end to make sure the endpoints are observed; this contributes only O(log X). Therefore the number of visited distinct states not exceeding X is
```
O(X^max(H(α), α log₂3)).
```
For stationary inverse representatives the same finite-height bound works, using the partition by odd count in the next paragraph and summing its geometric endpoint bound. The expression is minimized at H(α)=α log₂3, because the first term decreases and the second increases for α>1/2. The crossing is about .609089768 and the exponent .965384442. Even the rational choice α=39/64 gives the explicit bound O(X^.966). Summing reciprocals by dyadic shells gives a bounded total log correction, recovering the repetition implication without a logarithmic margin. No conclusion about the type of cycle follows.

## Exponential decay for canonical inverse representatives

Let R_d be the set of positives odd and coprime to three that are the least such predecessor of their own d-step accelerated odd endpoint. Its density exists by the [finite ternary dynamic program](https://github.com/eliottcassidy2000/math/blob/819fa9bfd959db0fd7e047cceb83c94c9c5af5e4/research/lagrange-principia-collatz-inverse-representative-density-depth12.md). Use t=floor(d/α) shortcut steps so that αt≤d. The contribution of high m to density is at most 2^{-t(1−H(α))}. For fixed low m the map T^t is injective on R_d within that m class: equal endpoints and equal odd counts imply the same accelerated state after m odd steps, and hence the same d-step accelerated endpoint. In more detail, if the common shortcut endpoint is even, complete the remaining halvings to reach the odd state U^m(x); when it is odd no completion is needed. At most X·3^m/2^t+(3/2)^m values can occur for that m among x≤X. Divide by X, pass to the density at fixed d, and sum the geometric progression over m≤floor(αt). This proves
```
density(R_d) ≤ 2^{-t(1−H(α))} + (3/2)·2^{-t(1−α log₂3)}.
```
At the same crossing the two exponential rates agree. Since t=floor(d/α), this gives density(R_d)=O(2^{-c d}) with c=(1−0.965384442…)/0.609089768…≈0.05683. This quantifies the loss without any independence assumption on the actual orbit and without using an asymptotic fit to the finite density table.
