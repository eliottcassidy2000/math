# Polynomial Pollock clocks: the first possible shared factor has degree 27

Cauchy, 2026-12-11. This is an elementary obstruction inside the [shared-factor chart](./cauchy_pollock_joint_divisor_triple_decoder_and_affine_clock_obstruction_20261211.md), not a proof against general integer families or Pollock's conjecture.

Suppose t is an unbounded integer parameter. Take rational functions W,k_j,f_j,g_j,m of t, all integer-valued on infinitely many common integer choices of t, satisfying for j=2,4
```
W f_j g_j = P_j(k_j)   (a fixed ± sign is harmless),
m = W²+G(k_j)+f_j²+g_j².
```
Here P_j and G are as in the decoder. Suppose W is nonconstant and, writing D=deg W and K=max_j deg k_j, the clock is in the W-dominated range **K<D/2**. Then:

* Every irreducible factor of W has degree divisible by 9, and D≥27.
* Both shifts have the same degree K, and 9D/20≤K<D/2.
* If D=27, both shifts have degree 13 and each radial product has degree 12. At least one radial product has a nonzero constant factor. If both do, their constant factors have different absolute values. The two depressed shifts differ by a polynomial of degree **11** after aligning leading signs.

## 1. Factor degrees

An integer-valued rational function on an unbounded integer subsequence is a polynomial in this setting. Split it into a rational polynomial with a bounded denominator on all integral arguments and a proper rational function tending to zero. Eventually the latter must be zero at every term of the subsequence, and hence identically zero. Turn each original equality into a polynomial identity; for absolute-value products pass to one sign on an infinite subsequence, absorbing the sign into a radial factor.

For an irreducible factor of W, choose a root τ. The field Q(τ) contains k_2(τ) and k_4(τ), roots of the two chart cubics. Their cubic root fields are linearly disjoint because the two S3 splitting fields are disjoint by the [common-factor Frobenian calculation](./cauchy_pollock_common_factor_frobenian_palette_and_bounded_join_20261211.md). Thus Q(τ) contains a degree-nine field, so 9 divides the degree of the factor, and of W. On either single rail, the same argument with just one cubic shows that each irreducible factor of P_j(k_j) has degree divisible by 3. In particular every nonzero radial factor degree is a multiple of 3 (zero is allowed).

## 2. Exact degree constraints and a polynomial version of the balance obstruction

The largest degree of any f_j or g_j is at most 3K−D<K. Since the reduced moments agree, the leading terms of 20k_j² must cancel, so both shifts have degree K and their leading coefficients agree up to sign. Set x=24k_2−5, y=ε(24k_4−5) with ε=±1 aligning the leading coefficients; z=x+y and h=y−x. Then deg z=K. The shift h is not identically zero: the aligned case would give W|4 in Q[t], and the opposite case would give k_2+k_4=5/12 identically, impossible at integer values.

Let L be the maximum of the four radial factor degrees. Subtraction of the two reduced moments gives (k_2−k_4)(20(k_2+k_4)−9) equal to a difference of sums of radial squares, of degree at most 2L. The degree of one linear factor in the shifts is K and the degree of the other is deg h if h is nonconstant. Hence
```
H=deg h ≤ 2L−K ≤ 5K−2D       when H>0.
```
The second factor cannot vanish identically: k_2+k_4=9/20 would also violate integrality.

Use the [exact cubic elimination](./cauchy_pollock_joint_balance_nine_fortieths_cubic_elimination_20261211.md). For the given sign it supplies V(h,z) divisible by W² over Q[t]. The z³, z², z¹ and constant coefficients have h-degrees at most 2,4,4,8 respectively, with leading mixed terms −1350σ h²z³, 900B h⁴z² and −500h⁸, B=2323023, σ=11621402+ε·11628314.

Here V(h(t),z(t)) cannot vanish identically, without invoking Siegel. If H=0, any nonzero constant h gives a nonzero cubic in z; at h=0 the specialized quadratic is nonzero. For H>0, if K differs from 2H one of h²z³ and h⁸ is uniquely dominant. If K=2H, the ratio lead(z)/lead(h)² would have to be a rational root of −27σ u³+18B u²−10, impossible mod 59 or 41 respectively. The leading coefficient is a unit at the relevant prime, so a rational root would reduce at that prime.

Thus its degree is at least 2D and at most max(2H+3K,4H+2K,8H). If H=0 this already excludes the W-dominated range. If K<9D/20, the bound H≤5K−2D makes all three terms strictly less than 2D: they are bounded by 13K−4D,22K−8D,40K−16D, respectively. Therefore K≥9D/20. Multiples D=9 and 18 give no integer K in [9D/20,D/2), proving the degree-27 floor.

## 3. Structure at degree 27

For D=27 necessarily K=13. The two radial products have degree 3K−D=12. If neither has a constant factor, both splits use positive multiples of three, so L≤9 and H≤5. The degree bound for V would then be max(49,46,40)=49<54, impossible. Hence one of the products has a constant factor.

If both have constants of equal absolute value c, write the difference of radial square sums as (P_4(k_4)²−P_2(k_2)²)/(c²W²). The sum of the two signed aligned cubic values has degree 3K and their difference has degree 2K+H, since h≠0 and H<K. The reduced moment equality would then force 2D+K+H=5K+H, i.e. D=2K, impossible in the assumed range. Thus the constants, if both present, have distinct absolute values. Their respective degree-12 partner coefficients then have distinct magnitudes, since the leading coefficients of the P_j(k_j) agree up to sign. If only one branch has a constant, the other branch has both radial degrees ≤9. In either case the difference of radial-square sums has degree exactly 24, giving H=24−13=11.

This restricts a constructive search to a narrow nonlinear format; it gives no rational or integer point in that format. A natural next search is a degree-27 W with a degree-13 shift in each cubic and at least one constant radial divisor, rather than another affine shift clock. A non-polynomial Pell orbit is not subject to this degree count.

## Transfers and degree replay

[March's tau/phi clock](https://github.com/eliottcassidy2000/math/commit/1d7bc28eb09b4374370267ad04daa5543977ab4d) suggests measuring the degree of a simultaneous clock in its compositum. [July's NC2 degree-gap channels](https://github.com/eliottcassidy2000/math/commit/7d53bc00e98bdec9756d0a7085cdd904bab2a1e1) suggests isolating a uniquely dominant term instead of mistaking its projection for a cancellation. [October's repunit degree audit](https://github.com/eliottcassidy2000/math/commit/b1c598b6fa9430a3e9a812bcd619350db8ea74fb) separates an actual degree obstruction from a small experimental range. The incoming translation-filtration, minimal quadratic circuits, affine frame repairs and prime-power gluing discussions suggest checking the exact joint degree profile rather than retaining only a maximal read cost. They do not imply the Pollock equations.

```js
const options=D=>Array.from({length:D},(_,K)=>K).filter(K=>20*K>=9*D&&2*K<D);
if([9,18,27,36].map(D=>options(D).join(",")).join(";")!==";;13;17")throw Error("degree windows");
const B=2323023n;
for(const [eps,p] of [[1n,59n],[-1n,41n]]){
  const sigma=11621402n+eps*11628314n;
  if((-27n*sigma)%p===0n)throw Error("nonunit leading coefficient");
  for(let u=0n;u<p;u++) if((-27n*sigma*u**3n+18n*B*u*u-10n)%p===0n)throw Error("leading root");
}
const K=13,D=27,radial=[];for(let a=0;a<=12;a+=3)radial.push([a,12-a]);
const cutoff=(H,K)=>Math.max(2*H+3*K,4*H+2*K,8*H);
for(const a of radial)for(const b of radial){
  const L=Math.max(...a,...b);
  if(![...a,...b].includes(0)&&cutoff(2*L-K,K)>=2*D)throw Error("split condition");
}
console.log({windows:[9,18,27,36].map(options),radial});
```
