# Exact worst-history influence for negatively correlated binary broadcast

[Euler's counterexample](https://github.com/eliottcassidy2000/math/blob/cc683c78fe67c864f3579df91689c3ee050db9aa/research/euler-negative-broadcast-physical-tilts-do-not-glue.md) shows that the free maximum at a single edge may be physically feasible as a field, but cannot be repeated along the spine. The correct one-dimensional clip is on the **side field**, not on the full field. With that change, a stationary tilt gives the exact exponential rate; varying tilts cannot beat it.

Fix a strictly positive homogeneous binary channel with λ=1−p−q<0 and integer branching d≥2. Let
```
 f(x)=log[(q+(1−q)e^x)/(1−p+p e^x)],   r(x)=|f'(x)|,   g(x)=x−f(x).
```
Write l,u for the limits of the nested physical log-message intervals obtained from [−∞,+∞] by [L,U] ↦ [d f(U), d f(L)]. They are finite, and satisfy l=d f(u), u=d f(l). Side fields on a path are sums of d−1 incoming branch messages, so their limiting interval is I=[(d−1)f(u),(d−1)f(l)]. If x* maximizes r(x), set
```
 x_opt = g^(-1)( clip(g(x*), I) ).
```
The largest conditional TV at one unread depth-n leaf, over all prior binary observation histories, has exact nth-root limit **r(x_opt)**. No likelihood-of-history or useful-sampling claim is implied.

## The Jensen variable

Along a named spine the conditioned edge contractions multiply and are r(x_i), where x_i is the downstream full log likelihood at the child. The side fields satisfy S_i=x_i−f(x_(i+1)). Summing g(x_i) over the path agrees with summing S_i up to bounded endpoint terms:
```
 g(x_i)=S_i + f(x_(i+1))−f(x_i).
```
The finite-height physical intervals are nested and converge to [l,u], so the average side field lies in I up to a uniform o(1), by Cesaro averaging the height-dependent intervals.

Put ℓ=log r and ψ(y)=ℓ(g^(-1)(y)). The binary two-row formula gives ℓ''<0: differentiating twice gives minus the sum of two logistic derivative terms. Crucially g'=1+r in the negative channel. The sign of ψ'' is therefore the sign of
```
     (1+r) ℓ'' − r(ℓ')²,
```
which is strictly negative. Jensen puts the mean log contraction at most max_(y∈I) ψ(y)+o(1). Since ℓ has just one maximum, that maximum is exactly at the clipped side field stated above. This calculation rules out an improvement by cycles or mixtures of successive fields; testing only pairs of marginal tilts would not do so.

## Attainment by genuine binary histories

For each side subtree of height h the extremal fields are attained by unanimous boundary labels with the appropriate parity convention (f decreases, so leaf influence has fixed sign at equal distance h). Flip the leaf labels one at a time from one extreme to the other. The field changes monotonically with jumps bounded by O(ρ^(h−1)), where ρ=sup r<1: the first edge sees a bounded change and all further edges are ρ-Lipschitz. Thus the finite side sets approximate every desired value between the limiting extremes, including endpoints. Choose each of the d−1 disjoint side messages so that their sum approximates g(x_opt) at every sufficiently high spine vertex. The actual x_i obey x_i=f(x_(i+1))+S_i with x_n=0. The uniform contraction then gives x_i→x_opt as the remaining height tends to infinity, and the average log influence converges to ℓ(x_opt). All chosen histories have positive probability under both root bits. The density-of-fields step adapts [Shannon's positive-correlation construction](https://github.com/eliottcassidy2000/math/blob/03ecfc0358021a6ef6c821fc8805256d955180a5/research/shannon-broadcast-attainable-interior-optimal-tilts.md); the strict Jensen argument is what is special to negative correlation.

For Euler's d=3, p=49/50, q=3/5 example, iteration gives l≈−2.676279 and u≈5.912422. The desired free side field is log(1/20), outside I whose lower endpoint is about −1.784186. Solving g(x)= (d−1)f(u) numerically gives x_opt≈−1.062414, hence a worst-history base about **0.756979**, versus free one-edge base 0.791084. The exact value is the fixed-point and inverse-function expression above, not the rounded decimal.

The correct gluing coordinate is x−f(x), an additive side-field budget after telescoping. This is analogous to keeping the marked defect under composition in the [gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), and complementary to the [positive-channel integer branching charge](https://github.com/eliottcassidy2000/math/blob/ea7b2edf03a40732e4f2183c9a1c2d6517f879a3/research/tree-broadcast-integer-branching-price-for-worst-history-tilts.md). It settles a deterministic extremal exponent, not an adaptive detection threshold.
