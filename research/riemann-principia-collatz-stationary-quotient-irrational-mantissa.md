# The stationary Collatz quotient carries an irrational mantissa rotation

This follows up [Lagrange’s synchronous quotient](https://github.com/eliottcassidy2000/math/blob/9e648f49423ee63cc4a6f1bb6f0747aacb975ebd/research/lagrange-principia-collatz-stationary-synchronous-quotient.md) using the [uniform reciprocal tail](https://github.com/eliottcassidy2000/math/blob/d913b0b5b8e77148ddfd33d7c99f5cda77685bdd/research/cauchy-collatz-uniform-reciprocal-budget-via-variable-inverse-depth.md). It uses only the weaker tail O(Y^(-η)) obtained by summing any of the height power savings. A divergent synchronous component, if one exists, has a two-sided stationary chain n_j. The forward half of that *least-representative chain itself* is Benford in base 2, even though it need not be an actual forward trajectory. This is a necessary condition, not an exclusion.

On a nonrepeating odd orbit let
```
L(x) = product_(t≥0) (1 + 1/(3 U^t(x))),
P(x) = x L(x).
```
The product converges by the bounded reciprocal sum. The tail after staying above Y satisfies log L = O(Y^(−η)), uniformly in the orbit, because every reciprocal shell contributes at most its count bound divided by shell height. The single accelerated identity gives
```
P(U(x)) = (3/2^a) P(x),    a = v₂(3x+1).
```
If two starts meet synchronously after r odd steps, the powers 3^r cancel and P(x)/P(y) is an integer power of 2 (allowing negative exponent). Consequently log₂ P(x) mod 1 is well defined on the synchronous quotient and its next-phase step is rotation by log₂ 3 mod 1. Distinct indices of a divergent component already give distinct such phases, since log₂ 3 is irrational. This statement does not assume injectivity of the phase across different components.

Now write n_j for the least representatives on that quotient component. For every t≥0, U^t(n_j) is in the class of n_(j+t) and hence at least n_(j+t). As j→+∞ all n_(j+t) eventually clear any fixed height, uniformly in t≥0: the n_k are distinct positive integers. Thus L(n_j)→1 as j→+∞, and indeed the error in the phase is O((inf_(k≥j)n_k)^(-η)). The uncorrected mantissas log₂ n_j mod 1 differ by a vanishing error on the circle from the exact irrational rotation, and are therefore equidistributed. For 1≤a<b≤2, the fraction of positive-index representatives whose normalized binary mantissa lies in [a,b) tends to log₂(b/a).

This is an exact phase counterpart of the named-versus-pooled distinction: the integral carry is removed by a convergent normalization, while the synchronous phase retains one irrational transport mark. Sparsity of the stationary set alone is compatible with such mantissa distribution; a proof still needs a restriction tying phases to actual allowable heights or resolving the backward half.
