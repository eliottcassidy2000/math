# The full-phase average has a fractional wrap correction after its exact mixed drift

[Hadamard's leading full-phase correction](https://github.com/eliottcassidy2000/math/blob/e55f012fdc63f6c18284d3152941b165e17d1d48/research/gilbreath-ferrers-quantile-jump-layer-averaged-measure.md) includes the wrap jump. The independent [smooth interior expansions](https://github.com/eliottcassidy2000/math/blob/93843f63141466bc970e3956dca78cd3618b70a6/research/hadamard-ferrers-weak-all-order-jump-law.md) cannot simply be tested against a discontinuous full-phase cutoff at all orders. After retaining the exact slope drift in the first coefficient, that cutoff exposes a *fractional*, log-periodic next order.

Use I=[l,r]=[1/3,1], e=3^(−n), h=(3/8)^n, β=log_3 8, q=Q/8 with the right extension Q(v)=8Q(v/3) immediately beyond r, H(v)=2(1+2ev), and B=H′=4e. Write q_l=q(l+)=7/576 and q_r=q(r+)=7/72. Let J(t)=∫_0^t Q(z)dz and K(t)=∫_0^t J(z)dz. The exact-slope baseline and its exact first coefficient are
```
B0(e) = 2 ∫_I H(v) q(v)^2 dv,
B1(e) = 2(H(r)^2 q_r^3 − H(l)^2 q_l^3) − 4B ∫_I H(v)q(v)^3 dv.
```
Then the unnormalized phase average of the scaled remainder G_n is
```
∫_I G_n(v)dv
 = B0(e) + h B1(e) + [K(6h q_r)−K(6h q_l)]/(6h) + o(h^(1+β)).
```
The third term is positive and of exact order h^(1+β); its normalized coefficient has a nondegenerate interval of limit points. At e=0 the middle coefficient is the previously known wrap coefficient. The exact e-dependence must be kept: e h is larger than h^(1+β), while e h² is smaller. There is no separate h² term for this full phase integral once its baseline and exact first coefficient are subtracted.

[Weil independently obtained the same unweighted asymptotic with explicit drift constants](https://github.com/eliottcassidy2000/math/commit/0579c917aa17a76e9371639bef4c8426b3652e09), and [Euclid isolated the same surviving endpoint integral](https://github.com/eliottcassidy2000/abstract-structures/commit/ef6b99e880d9bd77cbb472c3b7a34fdc55c78d7a). The Fourier multiplier proof below makes the noncancellation quantitative at the level of individual modes.

## Proof

Use the exact affine-pullback integral from the [local expansion](https://github.com/eliottcassidy2000/math/blob/7b53149794e549b0d210e2edce5ea2a6042b5f98/research/heraclitus-ferrers-quantile-jump-layer-weak-expansion.md). With t=3hu and F_u(z)=(q(z)−u)_+, changing z=v+tH(v) for each u gives
```
∫_I G_n = 4 ∫_0^∞ [(1+tB)^(-2)
                        ∫_(l+tH(l))^(r+tH(r)) H(z) F_u(z) dz] du.
```
One factor in the denominator is the Jacobian; the other is H(z)/H(v)=1+tB. All u are in a common bounded interval. On the old interval, the leading change from the prefactor is −2tB, and its O(e²h²) error is negligible. On the two endpoint strips the frozen values are (q_l−u)_+ and (q_r−u)_+. Replacing H(z) on each strip by H at its endpoint and the prefactor by 1 costs O(eh²). Integrating these frozen heights using ∫u(q−u)_+du=q³/6 gives B1.

The right-side digit tails at **both** endpoints are the same: Q(l+z)=Q(l+)+Q(z), and Q_ext(r+z)=8Q(l+z/3)=Q_ext(r+)+Q(z). For the first identity use the first-digit rule Q(l+z)−Q(l+)=Q(3z)/8. Therefore F_u(η+z) beyond either endpoint η equals its frozen value plus Q(z)/8 on u<q_η, up to a remainder supported within O(h^β) of u=q_η. The remainder has height O(h^β), area in z O(h), so its integral is O(h^(1+2β)). In that digit-tail term freeze the H factor at 2 and the strip length at 6hu, at cost O(eh^(1+β)). The right-tail gain minus left-tail loss is exactly ∫_(q_l)^(q_r) J(6hu)du, the displayed K difference. All discarded orders are o(h^(1+β)) since 1<β<2 and e=h^(1/(β−1)).

Finally K(x/3)=K(x)/72, so L(x)=K(x)/x^(β+2) is positive continuous and multiplicatively 3-periodic. If L were constant then J would be a pure power, contrary to the already checked values J(1) and J(2/3). In log phase, the normalized K difference is a difference of two translates of L with unequal positive multipliers (6q_r)^(β+2) and (6q_l)^(β+2), divided by 6. It cannot be constant: any nonzero nonconstant Fourier mode of L is multiplied by the difference of two complex numbers of unequal magnitude. Irrationality of log_3 8 makes the h phases dense. This is an exact synthetic Ferrers transport asymptotic, not a prime-wall estimate.
