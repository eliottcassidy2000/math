# Sparse Rule 126 read errors have an entropy threshold

The [isotropic-noise limit](https://github.com/eliottcassidy2000/math/blob/a61ba35207b935ce7434585321ba824be5de3ed5/research/rule126-gray-panel-universality-nongaussian-read-noise.md) treats small independent errors spread across the panel. Sparse unit errors behave differently. On a k-bit Rule 126 Gray panel choose independently m_k uniform named read offsets, and put an error of magnitude one at each chosen offset (either sign, not necessarily random). Let E_k be squared Euclidean error after the exact linear inverse. Repeats are allowed; in the range below they vanish with high probability along with all response-support intersections.

Let m_k=floor(2^(αk)), 0<α<α_overlap=(1/2)log₂(4/(2+√2))≈0.11422335. Define I(x)=1−H₂(x) for 0≤x≤1, with binary entropy H₂, and x_α the solution to I(x_α)=α above 1/2. Then in probability
```
lim (log₂ E_k)/k =
 x_α                           for α ≤ 1−H₂(2/3) ≈ 0.08170417,
 α + log₂(3/2)                 for α ≥ 1−H₂(2/3) within the range above.
```
Below the threshold the typical error grows more slowly than its diagonal mean; a rare large inverse column dominates. Above it, many columns near relative support exponent 2/3 occur and the mean exponent is attained. This is about the exact public Rule 126 panel, not a statistical model for prime gaps or Rule 30.

## Why the supports separate

By the [signed transpose identity](https://github.com/eliottcassidy2000/abstract-structures/blob/b027e10588208a546e6f6d83e659f25e8a2150a7/abstract-concepts/rule126-gray-panel-reciprocal-spectrum.md), two inverse columns intersect iff their complemented offset masks have a common live Gray column in the opposite upper-bit phase. The [arbitrary-offset compatibility criterion](https://github.com/eliottcassidy2000/math/blob/5b641b2583aef89d4a897f553a3b9fba3f1f4f26/research/weil-rule126-arbitrary-time-sets-pair-obstruction.md) counts this by two states: equal and unequal higher bits. The matrix of numbers of eligible next bit pairs is [2 2; 1 2]. The total of compatible pairs is O((2+√2)^k), so the chance of any intersection is O(m_k² ((2+√2)/4)^k)=o(1). On that event signs do not affect the energy. Each chosen offset r has squared inverse column norm 2^popcount(r) by the [integral inverse law](https://github.com/eliottcassidy2000/math/blob/7ab9a2e4d7f4d50ff2bf95b2fedfb019c5a5714e/research/weil-rule126-gray-incidence-unimodular-inverse.md). Hence E_k is the sum of 2^W over m_k independent W~Bin(k,1/2), up to an event of probability o(1).

## Entropy calculation

In a fixed relative weight window near x, Stirling's bounds give probability 2^(−kI(x)+o(k)) as the window shrinks. Relative weights with I(x)>α+ε disappear by the union bound. For remaining weights, Markov's inequality on every population count (there are only k+1) bounds the energy exponent above by max {x+α−I(x): I(x)≤α}, with an O(ε) limit adjustment. For a lower bound choose a single weight tending to any x with I(x)<α. Its expected population is exponential, so its actual population divided by its mean tends to one by the binomial variance bound. By continuity this attains the same maximum. The function x−I(x) peaks at x=2/3, and its value there is log₂(3/2). Until the point becomes accessible the maximum is at x_α. The unconditional diagonal mean is m_k(3/2)^k, explaining the strict gap at small α without claiming independence after conditioning on nonoverlap.

The [observer-boundary catalog](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md) and [marked-versus-unmarked read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md) motivate distinguishing the selected physical offsets from a global error scale. In particular, the earlier isotropic variance does not determine the sparse-error exponent.
