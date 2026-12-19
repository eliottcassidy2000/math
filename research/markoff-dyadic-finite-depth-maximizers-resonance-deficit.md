# Finite-depth dyadic maximizers exclude resonance after the plane activates

Continue [Euler's sharp limiting maximizer theorem](https://github.com/eliottcassidy2000/math/blob/5e6c0a531c4e43003fe56b9570bb9988416c109e/research/markoff-dyadic-full-affine-maximal-density.md), using the [four-carrier affine census](https://github.com/eliottcassidy2000/math/blob/a5af6d073e01e55307ccb8060d59f93cd9c622fc/research/markoff-hurwitz-dyadic-full-affine-count.md). Define C_(s,n)(D)=2^n Pr(W²−2^s UV≡D mod 2^n), the normalized density in the positive-product chart. Take n>s≥3, which includes the actual triangular polynomial (s=m+1).

**The finite-depth maximum is already the limiting maximum**
```
M_s = 2^floor(s/2) · (3/2 if s even, 2 if s odd).
```
**But its maximizers are exactly the targets of even valuation h satisfying s−3≤h≤n−3 and unit part 1 mod 8.** In particular zero is strictly below the maximum at every finite n>s, by exactly 2^(s−1−floor(n/2)) in the normalized chart. Every nonzero limiting maximizer starts to tie the maximum precisely once its third unit digit is read (at n=h+3, subject to n>s).

## The terminal half-tail identity

Let a_i(D)=Pr(W²≡D mod 2^i). Counting the valuation of U gives the finite versus infinite formulas
```
C_(s,n)(D) = 2^(s−1)( Σ_(i=s)^(n−1) a_i + 2a_n ),
C_(s,∞)(D) = 2^(s−1) Σ_(i≥s) a_i.
```
For nonzero true square targets with h even and n≥h+3, the [odd-square register](https://github.com/eliottcassidy2000/math/blob/77731ccb84d7346ae3254999a385afe31c082d1c/research/markoff-local-square-product-dyadic-gate.md) has a_(i+1)=a_i/2 for all i≥n. Consequently the finite terminal term replaces the infinite tail exactly; such a target's finite density already equals its own limiting density. For D=0 the terms a_i=2^(−ceil(i/2)) give Σ_(i>n) a_i−a_n=2^(−floor(n/2)). This gives the displayed deficit from M_s.

For any target of odd valuation, a_i(D) is bounded at each i by a_i(0). The same holds for h even but h≥n−2, since its first two unit tests cannot exceed a_i(0). This includes all D≡0 mod 2^n. For h even and h≤n−3, the true square with the same valuation weakly dominates any nonsquare term by term. Its finite density is its limiting one, which reaches M_s exactly when h≥s−3 by Euler's theorem. For those h the nonsquare comparison is strict at i=h+3 in the counted range [s,n]. Thus no nonsquare ties, whereas the stated square targets do. The allowed interval always includes an even h for n>s. An exact rational replay of the square register checked s=3,…,8 and n=s+1,…,s+10 as a finite stress test.

For the original modulus 2^k with k=m+3+n, the total affine maximum is 2^(m−1)M_s, as the other three disjoint carriers have already stabilized strictly below this value. The corresponding deficit at resonance is rescaled by that same factor 2^(m−1). At a fixed n the maximizer test is an ordinary congruence test on the original critical value; none of these assertions requires knowing its later digits.

The [critical discrete cutoff](https://github.com/eliottcassidy2000/math/blob/4b935c9dff907abe7b95547ac06a6ee07fd26872/research/gilbreath-critical-tilt-unique-discrete-wheel-switch.md) suggests pricing the next physical digit before taking a limit; [marked affine valuations](https://github.com/eliottcassidy2000/math/blob/e6ca9a861f33046fdb18fbdf11f45330c8b2223d/research/gauss-markoff-affine-valuation-seam.md) keep the last free factor separate; the [two-grade Smith comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/01c4202c3b7130c639d4042389980f87ee2d73ea/sources/project04-marked-pencil-exact-two-grade-smith-thickness.md) separates equal limiting mass from the digit where it first becomes equal. This is a finite-depth refinement for the attached paper's one dyadic model.
