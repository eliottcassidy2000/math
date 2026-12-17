# A shifted early map gives a polylogarithmic far-edge twin test

The [power-width far-edge pool](https://github.com/eliottcassidy2000/math/blob/85db3967d34e7e6a4a898f59d2afd418f4a3bbcc/research/hardy-littlewood-power-width-far-edge-by-ordered-near-meetings.md) uses two early maps R and R² whose direct and double-jump landing bands have comparable widths at fixed power scales. For subpower scales those widths need not be comparable. Instead move the direct early map by half an ordinary waiting interval **before the final early jump**. The result is one sufficient positive pool using only separations
```
h > X − O((log X)² log log X).
```
Only o(1) relative error on the pooled estimate is required. Its expected late count still tends to infinity; no four-prime estimate on this pool is proved here.

## Explicit arithmetic test

Let t=log X, λ(t)=e^(−t) t² log t, S(t)=t−λ(t), and V(X)=2C₂∫₂ˣ du/log²u. Set R(t)=log t and T(t)=R(R(t)−1/2)=log(log t−1/2). Require
```
(1/2) Σ_(W∈{R,T}) {
 A(exp W(t)) [A(X)−A(exp S(t))]
 / [V(exp W(t)) (V(X)−V(exp S(t)))]
} = 1+η(t),   η(t)→0.
```
The two early cutoffs in ordinary height are log X and log log X−1/2, respectively. The late interval has width asymptotic to (log X)² log log X, and its predicted twin population is asymptotic to 2C₂ log log X. All separations have the advertised lower bound. The weights are the inverse individual rectangle predictions and the requirement concerns their positive average, not separate estimates. With the ordinary upper-sieve bound, the pooled condition implies A(X)∼V(X). It is a sufficient test only; the qualitative twin asymptotic need not imply such a short late-interval estimate.

## Waits measured in log time stay uniformly useful

Use a(t)=A(e^t)/V(e^t) and b(t)=V(exp S(t))/V(e^t). The exact normalized recurrence is a(t)=b a(S(t))+(1−b)(1+η)/[(a(R(t))+a(T(t)))/2]. As in the power-width proof, 1−b≍λ(t), and iterating positive waits over physical log length one with the sieve upper bound on the denominator yields a uniform positive floor for a(t). Thus f(t)=log a(t) is bounded, with f(x)≤f(y)+C(y−x) for large x≤y, by monotonicity of A. The logarithmic recurrence is
```
f(t)=w(t) f(S(t)) − p(t) f(R(t)) − q(t)f(T(t)) + O(λ(t)|η(t)|),
w+p+q=1,    p,q≍λ(t),    w=1−Θ(λ(t)).
```
As before, unrolling waits to physical log length one gives mass bounded below on either jump type in any fixed subinterval of the wait. The mesh increments are λ(S^j(t))→0 and the accumulated waits are bounded, so products of the w's stay bounded below. This holds at both the original and the early log scales.

Keep direct negative T-jump leaves after first waiting up to one. Expand negative R-jump leaves through another wait up to one and take their R-jump leaves, which have positive sign. Thus the two named families land at
```
negative: R(R(t−d₀)−1/2),
positive: R(R(t−d₁)−d₂),       0≤d₀,d₁,d₂≤1.
```
Since R(t−d)−R(t)=o(1) uniformly on the first wait interval, all positive leaves with d₂≤1/4 arrive **later** than every negative leaf; those with d₂≥3/4 arrive **earlier** than every negative leaf. Each of these two groups and the negative group has total absolute coefficient bounded below by a fixed positive constant. And all these landing points lie within a log interval of length o(1), since R changes by o(1) over fixed shifts at the tending-to-infinity input R(t).

For an upper bound pair earlier positive mass with later negative mass and use the one-sided count modulus to pay only o(1); for a lower bound pair the later positive group instead. Unsigned mass before pairing is one; in either direction a fixed positive fraction is paired. The recurrence errors sum to o(1) because each path spends at most two units of actual log wait and the per-step error has its mesh factor λ. All terminal addresses diverge, so limsup |f| contracts by a fixed factor and is zero. The offset 1/2 is used to position one direct branch between two positive arrival families. It neither asserts exact clock resonance nor compares independent primes.

The same proof works with late width (log X)² L(X) for any slowly increasing L→∞ with λ(t)=e^(−t)t²L(e^t) tending to zero, for example iterated logarithms, since the proof only uses the near-step mesh vanishing and the asymptotic 1−b∼λ. The slowly growing factor ensures the late predicted count diverges; this does not show such a short-interval relative estimate on primes. [The dyadic Green-energy route](https://github.com/eliottcassidy2000/abstract-structures/blob/fbb3869bcf3245ddfadaa2edbd8728ec645c7b5c/abstract-concepts/hardy-littlewood-dyadic-pair-pair-green-energy.md) uses a different signed four-prime aggregate; [the moving singular-series threshold](https://github.com/eliottcassidy2000/math/blob/a25c77b424784904239e9d234599cb801bc18f35/research/parallel-prime-shift-local-singular-series-uniform-threshold.md) controls the sieve weights, not the needed actual prime rectangle counts; [the common parity clock](https://github.com/eliottcassidy2000/math/blob/40c2af00d9176dfae921125c0ea65327296f81d2/research/hardy-littlewood-far-edge-rectangle-family-common-parity-clock.md) gives the exact-meeting predecessor of this ordered offset.
