# A compact one-window Hardy–Littlewood test with square-root recovery

[Gauss's forward overflow test](https://github.com/eliottcassidy2000/math/blob/f3072703f7c073a53ee9483a035d0b96d57361fa/research/gilbreath-overflow-optimal-noisy-inverse-and-single-twin-window.md) uses a continuous kernel vanishing at its left endpoint. Its inverse is second order, with a sharp cubic-root bound for monotone count models. If a jump in the weight is allowed, one shape with **finite support** gives a first-order inverse and a sharp square-root bound instead.

Use the same normalization f(t)=A(exp(t))/V(exp(t))-1 for the twin count A and predicted count V. Extend f boundedly below a fixed large cutoff t0. For fixed L>0 observe the continuously shifted backward window
    H(t) = integral_0^L exp(-z) f(t-z) dz.
Its Fourier multiplier at real frequency s is (1-exp(-(1+is)L))/(1+is), never zero. More explicitly define E(t) = integral_0^infty exp(-z) f(t-z) dz. Then
    E(t) - exp(-L) E(t-L) = H(t),
    E(t) = sum_(j>=0) exp(-jL) H(t-jL),
    (D+1) E = f.
These identities hold for locally bounded right-continuous f, and the series converges by the bounded extension in the past. This uses one compact shape, not one scalar or finitely many observations.

## Conditional recovery and sharpness

If |H(u)|<=epsilon for all u>=T, iterate the identity to the last t-jL>=T. For t>=T+1,
    sup_(|u-t|<=1) |E(u)| <= epsilon/(1-exp(-L)) + C_T exp(-(t-T-1)),
where C_T may be taken as the supremum of |E| on [T-L,T]. In particular H(t)->0 gives E(t)->0. The converse f(t)->0 implies H(t)->0 by compact averaging.

For small eta=sup_(|u-t|<=1)|E(u)|, a one-sided smooth unit-mass bump of width delta<=1 averages f with absolute value O(eta/delta), by integration by parts using (D+1)E=f. As V(exp(t)) is increasing with bounded logarithmic derivative and A is nondecreasing, a forward average of f+1 is at least exp(-C delta)(f(t)+1); a backward average is at most exp(C delta)(f(t)+1). This works with right-continuous counts and bounds |f(t)| by O(delta+eta/delta). Choosing delta=sqrt(eta) proves square-root recovery. In the [pinned triangle-deficit identity](https://github.com/eliottcassidy2000/math/blob/d85ab97d08f86b4c85351f5dfd9cce938c984d8a/research/heraclitus-twin-triangle-deficit-two-log-windows-pell-recovery.md), the normalized deficit is consequently O(eta+V(exp(t))^(-2)).

The exponent is sharp even for integer monotone count models. Take f(t)=c cos(s t)/s for large s and small fixed c. The function V(exp(t))(1+f(t)) is increasing and, viewed as a function of X=exp(t), has derivative <1 for large X. Rounding down at integer X and then holding constant between integers gives a genuine monotone model with at most one count per integer and normalized rounding error O(1/V(exp(t))). Before rounding the multiplier bounds give window amplitude comparable to s^(-2) for fixed L, while the unsmoothed amplitude is c/s. Take late peaks so the rounding error on each compact window is negligible. The square-root rate cannot be improved on this class.

For L=log 2 this uses only X/2 through X. It is a convenient finite-range sharpening of the equivalence, not the missing arithmetic bound H(t)->0. A causal boundary jump improves conditioning but does not supply twin-prime correlation. The connection to [marked-bit readout](https://github.com/eliottcassidy2000/abstract-structures/blob/c5308e11d656d79945137718756458e0bda2810f/abstract-concepts/marked-bits-versus-complete-low-residue-cooling.md) is that retaining an endpoint changes which and how much signal can be recovered, not whether the arithmetic source supplies it.
