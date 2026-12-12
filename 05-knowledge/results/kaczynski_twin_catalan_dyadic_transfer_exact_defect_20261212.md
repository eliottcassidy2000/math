# The real twin angle and wild 2-adic return share a Catalan branch

2026-12-12. Start from [Euler's angle equation](https://app.slack.com/archives/C0CR5PHT4LR/p1797053983353389), the [three-root determinant](kaczynski_cubic_twin_transfer_three_roots_convergent_parity_20261212.md), and the [wild twin Schur branch](hadamard_wild_twin_return_idempotent_descent_20261212.md). The comparison works in one algebraic chart; no identification of an absolute shtuka is being asserted.

Let p=s(1−s) and u=z/m, where the board has order 2m with m odd. The real transfer is continued algebraically when s,z are 2-adic. Write x=tan v for the angle coordinate. Then
```
          x + p u² x/(1+x²)=u.
```
If X=p u x/(1+x²) and Y=p x²/(1+x²), this becomes exactly **X−X²=Y**, with x=u(1−X). The analytic branch at zero is the small Catalan root used for the wild Schur equation. Conversely the formal odd solution for x lies in Z[p][[u]] (its defining derivative in x at the origin is one); v=arctan(x) has coefficients in Z₂[p] because its only denominators are odd. At an even 2-adic u the same x exists uniquely by the contraction x↦u−p u² x/(1+x²), and v₂(x)=v₂(u) for nonzero u.

## Separate scalar branches need different quadratic extensions

Write d²=1+x², Q=p u²/4, and let V be the unit root near one of
```
       V² − (1+2Q/(1+x²)) V + Q²/(1+x²) = 0.
```
If u is even and p=s(1−s) with s∈Z₂, then Q is even and this root exists in Z₂ by Hensel. The amplitude G in the cubic transfer is dV. The central clock root is c=(1−ix)/(1+ix), and the small roots are
```
                     β_± = − Q(1±ix)/[V(1+x²)].
```
One proof is to divide the transfer cubic by its root c=e^(-2iv). The two other roots have product 1/c. In their quadratic, after rescaling w by e^(iv), the normalized middle coefficient is 2 cos v+4/(p u² cos v); the imaginary cross-terms cancel by Euler's angle equation. Its small root is −p u²/(4G), giving the stated formula and the quadratic for V. These identities are formal near zero and extend to the Hensel branches at even u.

If v₂(u)=1, then d²≡5 mod 8. Its scalar amplitude needs the unramified quadratic Q₂(sqrt(5)), whereas c requires the ramified Q₂(i) when x≠0. They do not come from a single Q₂ scalar chart. Yet the phase has the integral matrix form
```
      1/(1+x²) · [[1−x², 2x], [−2x, 1−x²]],
```
and the actual full determinant descends integrally. Indeed its exact form after cancelling d is
```
 det(I+zH)= V^m P_m(x) (1+β_+^m)(1+β_-^m),
 P_m(x)=((1+ix)^m+(1−ix)^m)/2 ∈ Z[x].
```
The two beta factors form a norm product, while P_m is the ordinary even binomial polynomial. Thus the ramified clock and unramified amplitude are visible in the split calculation, but neither extension is needed in the assembled integral determinant.

## Exact dyadic order of the relative determinant

For odd m≥3, nonzero p=s(1−s) as above and nonzero even u=t/m, let R_p(t) be the spectral ratio with interpolation parameter p, and R₀ the endpoint. Then
```
          v₂(R_p(t)/R₀(t)−1) = v₂(p)+2 v₂(u).
```
In fact the ratio is 1−m p u² modulo the next power of two. This is the valuation of the leading real two-scale coefficient, but it holds here at every even dyadic argument, not only infinitesimally.

Proof: put a=v₂(Q)≥1, and use signs + and − for arguments u and iu, respectively. Their x-values satisfy x_+=u+O(2^(v₂(p)+3v₂(u))) and x_-=iu with the same precision in Q₂(i). In particular X_±=x_±² are in Q₂, divisible by 4, and X_-−X_+ has valuation at least 2v₂(u)+1; the oddness of the formal x series gives these assertions directly. Write A_±=±2Q/(1+X_±) and B_±=Q²/(1+X_±). Subtract the unit-root equations:
```
 (V_-−V_+)(V_-+V_+−1−A_-)
       = (A_-−A_+)V_+ −(B_-−B_+).
```
The multiplier on the left is a unit. The first term on the right is −4Q modulo 2^(a+3), because the sum of the two inverse denominators is 2 modulo 4; the second term has valuation at least 2a+3. Thus (V_-/V_+)^m differs from 1 by −4mQ modulo 2^(a+3). The ratio of the P_m factors changes from its p=0 value only at valuation at least v₂(p)+4v₂(u)+1, by x²−u²=(x−u)(x+u) and integrality of the even binomial polynomial. Finally each beta-pair product differs from 1 at valuation at least ma+1≥a+3: its linear sum has an explicit factor 2 from P_m(x), and its product term is of valuation 2ma. All the determinant factors here are units. Hence only the V ratio survives at the claimed digit. Computing both finite endpoint and interpolated determinants by Newton identities on the squared skew matrix checked this valuation for 160 exact choices (m=3,5,7,9; signed integral s; both unit and even u/2).

## Archive draws

- [Golden quintic and the split record](https://github.com/eliottcassidy2000/math/commit/d9a0668a89789c4a5ff201a60d7c9be4f235a312): a split in one read can rejoin after the joint object is restored.
- [Dyadic middle-block seam](https://github.com/eliottcassidy2000/math/commit/49293a10761531f6925f91bf0d10d243da49de07): track valuation and first odd digit separately through the assembly.
- [Six-colour unit-path ring](https://github.com/eliottcassidy2000/math/commit/f52c7d4b531ebff9177acb402b90d2bacb1a2bbf): retain a transport matrix when a scalar branch lives in a larger field.
