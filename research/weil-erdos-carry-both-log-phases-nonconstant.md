# Both carry-weighted near-balance log phases oscillate

The [two-term stationary carry formula](https://github.com/eliottcassidy2000/math/blob/3e50171269748b05b41c742fde80f91185e58735/research/shannon-erdos-carry-near-balance-two-exact-log-phases.md) has nonconstant normalized prefactors in **both** terms. The concentrating cylinder in the carry law is a pure repeat, not the BBA block used in [the fair-word case](https://github.com/eliottcassidy2000/math/blob/f280399c6af12280fa7f48a2532957fd306dd0ea/research/weil-erdos-near-balance-log-phase-nonconstant.md).

For a stationary incoming row x=(u,v,w), put h(x)=3u+2v+w. In the invariant region h(x)≤(15/2)v. For k≥1, xA^k=(4^k u,6^k v,6^(k−1)v); therefore the probability, conditional on x, of k consecutive repeats is
```
h(xA^k)/(8^k h(x)) ≥ (4/15)(3/4)^k .
```
Conditional on these repeats, the post-switch read T from the row at their end is
```
T = 1 / [4((2/3)^k u/v + 1/6)] ∈ [3/2 − (27/2)(2/3)^k, 3/2].
```
Here the width bound uses the derivative bound 9 for t↦1/[4(t+1/6)] on t≥0 and u/v≤3/2. Stationarity makes this a concentration statement about the CDF inputs in the two-term formula.

The weight for F0 is (52/3)(u+w)/h(x), uniformly bounded below by using (u+w)/v≥1/6 and the upper bound on h(x)/v. The weight for F1 is 12v/h(x), again bounded below. Thus both weighted CDFs put at least a constant times (3/4)^k in an interval of width O((2/3)^k) ending at 3/2. For each H_i, the ell=0 term alone transfers this lower bound to an increment of H_i, because every term is increasing and the weights are positive. Each H_i consequently fails a pointwise Lipschitz bound at 3/2, and even a Hölder bound with exponent above log(4/3)/log(3/2). In particular it cannot be a constant multiple of the smooth power appearing in its normalized prefactor. This comparison works for the secondary term as well as the leading term: the secondary phase weights the same concentrating rows, even though its outer summation uses a different decay factor.

The actual digit law, the fair-word law, and the Euclidean [balanced-seam neighborhood law](https://github.com/eliottcassidy2000/math/blob/15e00597e1d1791d4ff6f0878eb634f33d12c6c9/research/weil-erdos-balanced-seam-double-accumulation-tube-law.md) therefore distinguish three sampling rules. This does not settle either unrestricted Erdős problem.
