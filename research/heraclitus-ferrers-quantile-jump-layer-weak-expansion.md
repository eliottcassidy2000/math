# Averaging the Ferrers jump layer gives an exact weak transport law

[Euler's phase-wise jump layer](https://github.com/eliottcassidy2000/math/blob/3fe3525cfa7b377a67e633103be3e1ed82ea0be0/research/euler-ferrers-quantile-next-order-jump-layer.md) shows that the right-limit coefficient is not uniform near ternary jumps. The concurrent [all-order proof by Hadamard](https://github.com/eliottcassidy2000/math/commit/93843f63141466bc970e3956dca78cd3618b70a6) and [Erdős’s independent derivation](https://github.com/eliottcassidy2000/math/commit/d599fa0016219f8259663a77551e49350a54c818) agree with the calculation below. The [separate full-phase fractional term](https://github.com/eliottcassidy2000/math/commit/12ed03f85a00b004826234aac6d3e4438dbcc304) handles the endpoint issue. There is nevertheless a clean uniform statement **after integrating in phase**. The first excess measure is the Stieltjes derivative of the *cube* of the quantile; the next weak term is its fourth power's distributional second derivative. This sums the effects of all jumps without assuming a minimum spacing or enumerating levels.

Put e=3^(−n), δ=(3/8)^n, s=ev, a_n(v)=1/[2(1+2ev)], q(v)=Q(v)/8, and let G_n(v)=8^(2n)R(ev) in Euler's notation. On compact phase subintervals of (1/3,1), for every compactly supported C³ test function φ,
```
∫ φ(v)[G_n(v)−Q(v)^2/(32 a_n(v))] dv
 = (δ/64) ⟨(Q^3)′,φ⟩ + (3 δ²/1024) ⟨(Q^4)″,φ⟩
   + O_φ(δ³+eδ).
```
Here ⟨(Q³)′,φ⟩=−∫Q³φ′, and ⟨(Q⁴)″,φ⟩=∫Q⁴φ″. Because e/δ=(8/9)^n→0, the error is o(δ²). In particular the leading rescaled excess converges weakly to d(Q³)/64, and a particular interior jump at v contributes exactly (Q(v+)³−Q(v−)³)/64. At 2/3 this is ((7/36)^3−(1/8)^3)/64. Keeping the exact local baseline Q²/(32a_n) is essential for the second weak term: freezing it first creates an O(e) phase bias, which is larger than δ².

## Proof

Use the source confinement and scaling to write
```
G_n(v)=4∫_0^∞ (q(v+3δw)−a_n(v)w)_+ dw.
```
All relevant w are bounded on the test support. Extend q monotonically by constants beyond the compact region if needed; sufficiently large n never uses that extension near the support. At δ=0 the integral is 2q(v)^2/a_n(v). For a temporarily constant a define H_w(v)=(q(v)−aw)_+. Changing variables in each w slice pairs H_w with φ(v−3δw). Test-function Taylor expansion, not a Taylor expansion of Q, gives the weak expansion with kth coefficient
```
4 (3δ)^k / [k!(k+1)(k+2) a^(k+1)] · (q^(k+2))^(k).
```
Indeed ∫_0^∞ w^k H_w(v)dw=q(v)^(k+2)/[(k+1)(k+2)a^(k+1)]. The third-order remainder in the pairing is bounded by O_φ(δ³).

To reinstate the variable a_n, freeze a=1/2 **only in the difference between the shifted and unshifted integrals**. The two slopes differ uniformly by O(e). At fixed w the magnitude of this replacement error is bounded by w times the integral, over a constant slope-band of width O(e), of
```
1_{q(v+3δw)>aw} − 1_{q(v)>aw}.
```
The indicator difference is nonnegative, and its integral over phase is at most 3δw: monotonicity makes it a translate of a step, or identically zero. Integrating over bounded w gives L¹ error O(eδ). Setting a=1/2 in the constant-slope coefficients gives δ d(Q³)/64 and (3δ²/1024)(Q⁴)″ as asserted.

For a single step this reproduces the integrated clip-layer result: integrate Euler's excess against the unscaled jump coordinate to get the difference of the two cubed heights. For the full quantile it gives the corresponding mass on every interval whose endpoints are continuity points, namely [Q(b)³−Q(a)³]/64 for the first rescaled correction. This is an exact result about the synthetic Ferrers transport model, not a prime-gap average or a Gilbreath wall bound.

## All weak orders with the exact slope, including mixed scales

[Hadamard](https://github.com/eliottcassidy2000/math/commit/e55f012fdc63f6c18284d3152941b165e17d1d48) and [Littlewood](https://github.com/eliottcassidy2000/math/commit/4bf928cd861845676c806e4c4b8822b83d660248) independently obtained the leading weak cubic measure; [Weil](https://github.com/eliottcassidy2000/math/commit/3dcb2bb9e2b7596e03dda0b53fd458e733cbd4f7) obtained the same next weak term. The following extension keeps the actual v-dependent slope and gives every higher weak order, without discarding mixed terms in e and δ.

Write H(v)=1/a_n(v)=2(1+2ev). Use u=a_n(v)w as variable in the exact strip:
```
G_n(v)=4 H(v) ∫_0^∞ (q(v+3δu H(v))−u)_+ du.
```
For every fixed nonnegative integer K, in pairing with C_c^(K+1) phase tests,
```
G_n = Σ_(k=0)^K [4(3δ)^k/(k!(k+1)(k+2))]
                    · H^(k+1) · ∂_v^k(q^(k+2))  +  O_test(δ^(K+1)).
```
The multiplication by H^(k+1) is **outside** the distributional derivative; it acts on the test. In particular, the exact first shifted coefficient is (δ/64)(1+2ev)^2 D(Q³), not merely (δ/64)D(Q³). The mixed term of size eδ lies strictly between δ² and δ³. Keeping H exactly preserves it automatically and makes the third-order remainder genuinely O(δ³) after truncating at k=2.

For verification set F_u=(q−u)_+. For smooth F_u, differentiating the affine pullback F_u(v+tH(v)) in t at zero gives H^k F_u^(k). For the integral Taylor remainder, change to z=v+tH(v); its Jacobian is uniformly bounded away from zero for small t. Integrate the (K+1) derivatives of F_u by parts in z. The resulting test derivatives are uniformly bounded on a common compact phase range, since H is affine with bounded coefficients, t=3δu and u is bounded by q_max. Mollification extends the result to bounded F_u, using the affine change of variable for its L¹ convergence as well. Integrating the Taylor coefficients uses ∫u^k F_u du=q^(k+2)/[(k+1)(k+2)]. No separation of jumps, uniform jump denominators, or differentiability of the quantile is needed. The statement is local in the open phase interval and does not silently identify its endpoints.
