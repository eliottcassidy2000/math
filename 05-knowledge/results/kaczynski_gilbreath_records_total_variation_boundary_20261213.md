# Exact total-variation transition for retained negative-wheel records

This continues [Euler's negligible-record theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/3f9b71c4ddf09b6c92b8e441cd2db0d8486e121c), the [rank-one band correction](https://github.com/eliottcassidy2000/math/commit/551dd6be72dec33cc7532af06853b6eb315636ac), and the [negative-wheel saddle](https://github.com/eliottcassidy2000/math/commit/92c0235a05df05c13291d20ae7d7fb055f65d181). Keep the fixed-index density hypotheses there. All statements are about the limiting wheel, not prime tuple occurrence.

Write x=K'(t), σ²=K''(t)∼A/(t log t), and P_t for the exponential tilt. Let B_t be **any deterministic set of prime coordinates**, with complement C_t, and Z=(W_B−E_t W_B)/σ. Suppose Var_t(W_B)/σ²→θ in [0,1]. Let P^*_B be the law of the entire retained record under original probability conditioned on W>x, and P_{t,B} its tilted product law. For 0≤θ<1,
```
dP^*_B/dP_{t,B} = (1−θ)^(-1/2) exp(−Z²/[2(1−θ)]) + o_{L¹(P_{t,B})}(1).
```
Consequently the total-variation distance (convention: half the L¹) converges to
```
D(0)=0;   D(1)=1;
D(θ)=2[Φ(r/√(1−θ))−Φ(r)],  r²=−(1−θ) log(1−θ)/θ  (0<θ<1).
```
Near zero D(θ)∼φ(1)θ. This is the sharp transition for **the record marginal**, even if its complement has no high-frequency reserve. If a reserve survives, the reweighted whole record and the exponential overshoot also factor in joint total variation. Without a reserve the latter can fail maximally, while the marginal transition is unchanged.

## The reserve-free local window

Take θ<1, put β=1−θ, H=t(W_C−E_t W_C), and D=tσ. The tilted Lyapunov bounds in the saddle proof give H/D⇒N(0,β), and apply to each selection because summands are independent and absolute third moments only decrease. We claim, uniformly over z∈R,
```
D E_t[g(H−z)] = φ_β(z/D) ∫g + o(1),
      g(v)=exp(−v)·1_{v>0},
```
where φ_β is the centered Gaussian density of variance β. Here only the local probability at raw width one is needed, not a density for H.

First, some positive multiple of t/log t complement primes belong to p/t∈[a,b] and j≤J_0 for fixed 0<a<b<∞ and J_0. Indeed the original saddle variance estimates make the two exterior bands contribute arbitrarily little normalized variance. In a compact band, for j>J_0, J=2 has tilted probability 1−O(1/j+1/p); the single-coordinate variance is then O((1/j+1/p)/p²). Thus bounded indices in the compact band must retain positive variance, and the per-prime upper bound there proves the count claim. Both J=1 and J=2 have probabilities bounded below on the retained bounded-index compact band, and their gap in H equals t log((m−1)/(m−2))=1/(v_j(p/t))+O(1/t), uniformly. At raw frequency ξ the characteristic factor is bounded above in modulus by exp(−c sin²(ξ·gap/2)). Hence for sufficiently small fixed ε>0 the product is ≪exp(−cD²ξ²) when |ξ|≤ε. For each fixed M>ε, it is ≪exp(−c_{ε,M}D²) uniformly on ε≤|ξ|≤M: for every j≤J_0, remove u-intervals where ξ/(v_j u) lies within a small δ of 2πZ. There are O_M(1) such intervals of total length O_{ε,M}(δ); the prime number theorem bounds their total prime count uniformly by O_{ε,M}(δ t/log t)+o(t/log t), even for moving endpoints in [a,b]. Choose δ small compared with the available count. All remaining factors have a gap phase bounded away from 2πZ.

For any integrable continuous test with bounded and compactly supported Fourier transform, Fourier inversion, the CLT, and these two bounds prove the claimed formula with that test, uniformly in z (the translation phase has modulus one). Here are details allowing the discontinuous g without any assumption about frequencies tending to infinity with t. A rescaled squared sinc, centered on an interval of length δ and bounded below there by a positive absolute constant, is a nonnegative band-limited majorant after multiplication by a fixed constant. For each fixed δ>0, the band-limited test formula shows limsup_t sup_z D P_t(H−z in an interval of length δ)≤Cδ. Now convolve g with an integrable, nonnegative Schwartz approximate identity κ_R of integral one and Fourier support [-R,R] (for example normalize the squared modulus of the inverse transform of a smooth compact bump and dilate it). The convolution is an admissible test and has integral one. To bound its error, translations of g by |v|≤η differ from g by O(1) in an interval of length 2η at its jump and by at most Cη times an integrable exponential envelope elsewhere. Interval concentration gives limsup of the uniformly translated error times D of O(η). For |v|>η the error is bounded by the sum of two translates of g, each with uniformly bounded scaled expectation by the length-one interval bound and a geometric sum. Integrate against κ_R, first let R→∞ and then η↓0. The test with a fixed overshoot interval or Laplace/Fourier factor follows by the same argument.

## Record marginal and the endpoints

For a record with normalized centered sum Z, changing from the tilted law to the original law on W>x gives conditional weight
`exp(K(t)−tx) E_t[g(H+DZ)]/P(W>x)`.
The already proved full tail prefactor is exp(K(t)−tx) φ_1(0)/D. The uniform local-window formula gives the displayed likelihood ratio even with uniform additive o(1). Under P_{t,B}, Z⇒N(0,θ); the correction changes its limiting variance from θ to θ(1−θ). Computing the variation of these centered normals gives the stated crossing formula and its small-θ limit. Further conditional marks extending the record via an identical kernel do not change the conclusion.

For θ=1, intersect B_t with a fixed compact window [a t,b t]. The fraction retained can be made to have liminf arbitrarily near one by the saddle's exterior variance bounds, while its complement has a positive constant fraction supplied by an index-two interval outside the compact window. On every subsequence one can pass to a convergent variance fraction for that smaller record, to which the formula already applies. Variation cannot increase upon forgetting coordinates. Let the window grow and use D(θ)→1.

If C_t has the Fourier reserve of Euler's theorem, its tilted density after division by σ converges uniformly to φ_β. Substituting this density directly in the joint record/overshoot derivative proves that the original conditional joint law is o(1) in TV from the corrected record times Exp(1); no interval smoothing is needed. In contrast, take C_t to be all wheel primes in a single fixed macroscopic interval, so it is finite for each t and its limiting variance fraction lies strictly between zero and one. Given the retained record, the overshoot is supported on finitely many values, so the joint law is singular to **any** record law times an independent exponential. This exhibits the precise difference between local-window readout and density-level gluing.

## Archive connections

- [Flat Petersen patches with curvature ledger](https://github.com/eliottcassidy2000/math/commit/218a37a084cb33ece15c95a125ac06e18606943b): keep the local flat pieces and isolate exactly what the seam charges. Here the tilted product law survives locally, and the seam charges a single scalar variance fraction.
- [Lonely Runner rational-grid alias families](https://github.com/eliottcassidy2000/math/commit/cf5eb39457b1a8be56be2fdcab24f85492c62e4a): equal coarse counts do not identify the good-time set. The companion distinction here is constructive: without a reserve the window readout works although the overshoot conditional on the complete record can remain purely atomic.
- [Hoffman–Singleton switch triangle discriminant pairing](https://github.com/eliottcassidy2000/math/commit/a4374425fb2ddb0ae1d510cffd2f978a4d5c5e60): the two sides must be compared through the pairing, not just isolated inventories. In this probabilistic setting the exact density ratio of the retained aggregate is that compatibility readout.
