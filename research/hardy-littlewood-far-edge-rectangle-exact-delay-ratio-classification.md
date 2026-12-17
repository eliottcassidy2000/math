# Which far-edge twin rectangles determine the first moment?

Let A(X) count twin starts, and write s₂=2C₂. Fix 0<α<β<1. Consider only pairs of twin starts p≤αX and βX<q≤X. The [locked-delay reduction](https://github.com/eliottcassidy2000/math/blob/c0fc9c6ff9149509f0a5ac31c4937532b02f411b/research/hardy-littlewood-parallel-quadruples-far-edge-cross-rectangle.md) gives an equivalence when α is a power of β. In the larger class of nondecreasing, integer-valued counting models with the same upper-bound scale, the exact criterion is:

* If log α/log β is irrational, the far-edge rectangle asymptotic implies the first moment.
* If log α/log β=A/B in lowest terms, it implies the first moment exactly when B is odd.
* For even B there are increasing integer counting models with at most one increment per integer that give the rectangle asymptotic and still miss the first moment.

Thus an arbitrarily thin far band can be chosen without an exact lock; incommensurate cuts work, as do every odd-denominator commensurate choice. A synthetic counterexample to an implication is not a statement about actual twins in the exceptional cases.

## Normalize the single rectangle

Suppose
```
A(αX)[A(X)−A(βX)] ~ s₂² α(1−β) X²/log⁴ X,
```
and A(X)≪X/log²X. Put a(X)=A(X)log²X/(s₂X). Nonnegativity and the upper bound on the difference imply a(αX) is bounded away from zero, hence so is a(X) at all sufficiently large arguments. Put u(t)=log a(e^t), τ=−log β, and σ=−log α. Dividing by the scale factors and logging as in the locked-delay proof gives
```
u(t)=w(t)u(t−τ)−(1−w(t))u(t−σ)+e(t),
δ≤w(t)≤1−δ,   e(t)→0
```
for a fixed δ>0. The logarithm is valid on a compact positive interval, and the convex weights follow by integrating the log-sum-exp derivative along the segment from zero to the two signed inputs.

The new input is one-sided continuity from counting monotonicity, with no smoothness assumption on A. For h≥0 and t large,
```
u(t+h)−u(t) ≥ −h+2 log(1+h/t) ≥ −h.
```
The statement is about rightward drops, not rightward increases. Choosing the orientation of each approximate return is therefore essential.

## Extremal propagation and signed near returns

Let S=limsup |u(t)| and choose a sequence t_j tending to infinity with u(t_j)→ϵ S for a fixed sign ϵ in {−1,1}. The relation with two coefficients bounded below by δ forces u(t_j−τ)→ϵ S and u(t_j−σ)→−ϵ S. Indeed their signed versions have limsup at most S and their uniformly positive convex combination tends to S. Inductively, for every fixed n,m,
```
u(t_j−nτ) → ϵ S,    u(t_j−mσ) → (−1)^m ϵ S.
```

If σ/τ=A/B and B is odd, use n=A,m=B. The addresses agree but the required signs differ, hence S=0. If σ/τ is irrational, odd multiples of σ/τ are dense modulo 1. For every Δ>0 choose positive n and positive odd m making nτ−mσ lie in (0,Δ) when ϵ=+1, or in (−Δ,0) when ϵ=−1. In either case the earlier of the two addresses tends to the **positive** extremum and the later to the **negative** one. The one-sided bound then gives 2S≤Δ. Let Δ tend to zero to conclude a(X)→1.

A quantitative variant follows by keeping the same finite pure paths. If the eventual limsup of |e| is E, and for each orientation there is a signed near return of length at most Δ using at most N steps in either path, then
```
2 limsup |u| ≤ Δ + 2 δ^(−N) E/(1−δ).
```
Indeed if M bounds the tail of |u|, the nonnegative deficit M−ϵ u propagates along either edge with at most δ^(−1) times the preceding deficit plus δ^(−1) times the error bound. Take M down to the tail limsup. This version trades the closeness of the return against the price of following it; it does not assume both-sided continuity.

## Even denominator: an integer monotone alias

Let σ=Ah, τ=Bh with A,B coprime and B even, so A is odd. Take u(t)=c cos(πt/h) for sufficiently small fixed c>0. Then u(t−τ)=u(t) and u(t−σ)=−u(t); equivalently e^{u(t)}=βe^{u(t−τ)}+(1−β)e^{−u(t−σ)} holds identically. The real model s₂X exp(u(log X))/log²X is eventually increasing and has derivative below one: its logarithmic derivative with respect to t=log X is 1−2/t+u′(t), and a sufficiently small c makes this positive and bounded. Floor this real function at positive integers and hold it constant between them, extending monotonically over a finite prefix. The normalized error introduced by rounding is o(1). Consequently the integer model has the predicted rectangle and a persistent first-moment oscillation.

The reverse implication is direct for every cut. As in the original reduction, the averaged singular series and upper sieve can handle the local-factor prediction and discarded shifts; the needed four-prime estimate on the retained far-edge rectangle is **not proved here**.

The [clock-versus-cokernel atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) prompted distinguishing an unsigned return from a signed alias. Three archive inputs: [two incommensurate marked samples](https://github.com/eliottcassidy2000/math/commit/f145d6ccf1a68d4f2b54c149b9028ba6fb12456a) suggest using approximate simultaneous returns instead of a single period; [dyadic marked clocks with opposite anchors](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) motivate testing odd parity separately from matching addresses; [Collatz first-crossing packets](https://github.com/eliottcassidy2000/math/commit/b5856050379c343303db3e4bea32074ac1c44af8) warn that a directional bound only pays for a crossing in the correct order.
