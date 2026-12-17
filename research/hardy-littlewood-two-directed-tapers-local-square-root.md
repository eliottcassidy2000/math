# Two directed compact tapers: strictly local square-root recovery

[Euler’s compact backward taper](https://github.com/eliottcassidy2000/abstract-structures/blob/70512d116526b2912face3c5a870b9c5044be88b/abstract-concepts/hardy-littlewood-single-compact-exponential-window.md) and Euclid’s forward version beat the [overflow kernel](https://github.com/eliottcassidy2000/math/blob/f3072703f7c073a53ee9483a035d0b96d57361fa/research/gilbreath-overflow-optimal-noisy-inverse-and-single-twin-window.md) in inverse order, but use geometric iteration and a history or tail. Opposite directions on the **same interval** eliminate its far endpoint exactly. This gives the square-root rate using only an arbitrarily small neighborhood of the two marked starts, with no previous count bound.

For H>0 and a=e^(−H), let
```
P(t)=∫_0^H e^(−z) f(t+z) dz,
Q(t)=∫_0^H e^(−z) f(t−z) dz.
```
Integration by parts, or distributional differentiation of the kernels, gives
```
(1−D)P(t) = f(t) − a f(t+H),
(1+D)Q(t+H) = f(t+H) − a f(t).
```
In particular `(1−a²)f(t)=(1−D)P(t)+a(1+D)Q(t+H)`. The two windows here interrogate exactly the same segment in opposite directions, not two disparate widths. Their transport matrix has determinant `1−a²`.

Fix t and δ≤1. If |P(u)| and |Q(u+H)| are at most ε for |u−t|≤δ, integrating the identity over [t−δ,t] and [t,t+δ] gives absolute means of f bounded by `(1+a)(1+2/δ)ε/(1−a²)`. For f(t)=A(e^t)/V(e^t)−1, monotonicity of A and bounded derivative of log V(e^t) sandwich the right-continuous value using those two means. Thus |f(t)|≪_H δ+ε/δ for small errors. Taking δ=√ε is sharp in the class of monotone count models: a sufficiently small c times cos(ωt)/ω has size Θ(ω⁻¹), whereas both window responses are O_H(ω⁻²). Flooring the increasing continuous count on integer X changes these sizes by O(1/V(X)) at arbitrarily late peaks. Under the triangle-deficit identity the normalized deficit is O_H(ε+V(e^t)^−2).

Why a single direction cannot give that strictly local guarantee in the same count class: fix a center T, take a smooth cutoff equal to 1 on [T−1,T+H+1] and supported in an enlargement by one on both sides, and set f(s)=c times the cutoff times exp(s−T) cos(2π(s−T)/H). Then P vanishes exactly for starts within 1 of T but f(T)=c. Choose fixed c sufficiently small depending on H so that the resulting cumulative count is increasing and increments by <1 per unit X before integer rounding. Rounding makes all those P readings O(1/V(e^T)) while f(T) stays bounded away from zero as T→∞. The analogous backward-only example uses exp(−(s−T)) and the backward support. This is a finite-neighborhood lower bound; it does not contradict the one-direction asymptotic equivalence.

No actual twin-count estimate is obtained. The aperture comparison is now sharp: one direction suffices with a long history, whereas two named opposite directions pay for a local endpoint determinant.
