# Complete polynomial Keller-mate classification in the separated toric family

2026-12-22. Extends [Gauss's formal inverse-root unbounded-degree argument](https://github.com/eliottcassidy2000/math/blob/c9bca5564c8a8a894f43d2d07491942f5c5f2213/research/gauss-keller-toric-formal-inverse-root-unbounded-coefficient-degrees.md) and [Weil's finite mixed-to-positive mate decision](https://github.com/eliottcassidy2000/math/blob/d0184b9061be909d71336f73fb2d35194c0f4c31/research/weil-planar-keller-signed-to-positive-weight-mate-decision.md). The repeated-zero hypothesis and the degree inequality are unnecessary if both ends of the Laurent coordinate are used and the balanced case is treated separately.

**Theorem (complete for this family).** Over C let
    P(x,y)=B(x)+A(x)H(x^k y),
where A is a nonzero polynomial, B arbitrary polynomial including constant, H nonconstant polynomial, and k≥0 integer. Then there exists a polynomial Q with {P,Q}=P_x Q_y−P_y Q_x=1 **if and only if**
    k=0, A is constant, and either deg B=1 or deg H=1.
In particular every nonconstant A is excluded and every positive toric exponent k is excluded, even for smooth/no-critical-point first coordinates. No claim that an arbitrary Keller first coordinate admits this separated toric form: the planar Jacobian conjecture remains open.

## 1. The linear-H rail

If H is linear, absorb its constant term into B and write P=B0(x)+C(x)y, C=x^k A·(nonzero scalar). If Q has highest y degree n>0 with coefficient q_n(x), the bracket's y^n term must vanish:
    n C' q_n−C q_n'=0.
Hence q_n/C^n has zero derivative in C(x), so q_n=γ C^n. Subtract γ P^n from Q (which does not change {P,Q}) and repeat, bringing Q to q0(x). Then −C q0'=1, forcing C to be constant. Conversely a constant nonzero C gives Q=−x/C. C constant is exactly k=0,A constant because A is polynomial. This already closes the linear rail independently of B.

## 2. Critical-value normalization of every nonlinear H

Now deg H≥2. Choose a critical point w0 (over C) with H'(w0)=0 and critical value c=H(w0). On the invertible punctured chart w=x^k y, the bracket becomes
    {B(x)+A(x)H(w),G(x,w)}_(x,w)=x^(-k)
if Q is polynomial, where G is polynomial in w and Laurent polynomial in x with finite exponent support. In particular P cannot have a critical point at any x≠0. Put C(x)=B(x)+c A(x). At w=w0, P_w=0 and P_x=C'(x). Thus C' is not identically zero and has no nonzero root. Consequently
    C(x)=C0+γ x^D,   γ≠0, D≥1.
For k=0 the change of coordinates is invertible even at x=0, so D must be1.

At the chosen critical point, H(w)−c has a zero of order N≥2 (c need not be zero). Take a local formal root coordinate z with H(w)−c=z^N, w=ψ(z), ψ'(0)≠0. Write ψ'=Σ c_j z^j and G(x,ψ(z))=Σ q_i(x)z^i. All q_i(x) have both a UNIFORM UPPER AND LOWER Laurent exponent bound, since ψ depends on w only and G had finite x-support. The exact bracket coefficient recurrence, on i=1+ℓN, is
    q_1=c_0 x^(-k)/(γ D x^(D−1)),
    (i+N)γ D x^(D−1) q_(i+N)
      = c_(i+N−1)x^(-k) + N A q_i' − i A' q_i.
This is Gauss's source recurrence but centered at an arbitrary critical value, not required to be a repeated root of H itself.

Let M=deg A and v=ord_(x=0) A, 0≤v≤M.

## 3. The two tails force a single monomial

If M>D, the highest degree δ_i of q_i is exactly
    δ_(1+ℓN)=1−k−D+ℓ(M−D).
Indeed the combined leading multiplier is Nδ_i−iM=−Nk−N(D−1)−M−ℓND<0, and the differential term degree exceeds −k by (ℓ+1)(M−D)>0, so the forcing term cannot cancel it. This is the original Gauss contradiction: δ grows beyond the uniform upper bound.

If k≥1 and v<D, do the SAME calculation at zero with the LOWEST exponent:
    ν_(1+ℓN)=1−k−D+ℓ(v−D).
The relevant lowest multiplier is Nν_i−iv=−Nk−N(D−1)−v−ℓND<0. Its differential-term valuation is lower than −k by (ℓ+1)(D−v)>0, so the forcing cannot cancel it. Now ν tends to minus infinity, contradicting the uniform LOWER bound. This is the genuinely new reflected recurrence: a degree-bounded formal lift can still fail at its opposite Laurent end.

For k≥1, if neither veto applies then v≥D≥M; since v≤M, necessarily v=M=D and A=a x^D. For k=0, D=1. If A nonconstant and M≥2 upper veto applies. If M=1 then A has a simple root x0, and at that root P_w=0 while P_x=B'(x0)+A'(x0)H(w) has a zero for some w because H is nonconstant and surjective over C. This is a genuine critical point. Therefore k=0 forces A constant. In that surviving ordinary separated-variable case P=B(x)+aH(y), H nonlinear, no critical points force B' a nonzero constant. Conversely linear B yields Q=y/B'.

## 4. Balanced toric rail fails even without a critical point

It remains k≥1 and A=a x^D, with C=C0+γ x^D. Then P=C0+x^D F(w), F(w)=γ+a(H(w)−c) nonconstant. If D≥2 every first derivative vanishes at x=0, contradiction. Thus D=1.

Subtract the irrelevant C0. Assign integer weight1 to x and weight−k to y; w=x^k y has weight0. P has weight1. A bracket of P with a weight-d term of Q has weight d+k, so its sole degree-zero source is the weight−k component Q_(−k). It alone must solve the full constant-bracket equation. It has the form x^(-k)J(w), where J is a polynomial and divisible by w (since a monomial x^i y^j of that weight has i=k(j−1)≥0, so j≥1). In the punctured chart the equation is now exactly
    F J' + k F' J = 1.
If J is nonzero of degree m≥1 and F degree d≥2, its top coefficient has nonzero multiplier m+kd; the left side has degree m+d−1>0. J=0 also fails. Thus no polynomial mate in the balanced case. (In fact the same argument excludes d=1, agreeing with section1.)

All cases complete. Critical values are used to obtain the single-monomial C, positive and negative exponent growth closes asymmetric scales, and weighted homogeneity closes the balanced survivor. The statement is insensitive to choosing a different critical value.

## Two smooth control families outside the prior repeated-root assumption

For any k≥1, P=x^3+x(x−1)^2(x^k y−2)^2 has no critical point: at x=0, P_x=4; for x≠0, in the w-chart P_w vanishes only at x=1 or w=2, and P_x there equals 3x². It fits H=(w−2)^2+1 with simple zeros, A=x(x−1)^2, B=x^3−A. Critical value c=1 gives D=3, v=1; the lower Laurent exponents are −k−2−2ℓ (upper degree does not grow).

For any k≥1, P=x(1+(x^k y)^2) is also smooth: P_x(0,y)=1, and at x≠0 the only zero of P_w is w=0, where P_x=1. It has D=M=v=1, balanced. The weight−k equation is (1+w²)J'+2kwJ=1, impossible polynomially. This shows why the reflected Laurent recurrence alone is not the whole theorem.

## Three archival structures

- [Prime fold containment by opposite valuations](https://github.com/eliottcassidy2000/math/commit/6869c14b79e4bd1aaa0f14dbcb82ef2654ee2d26) preserves opposite ends of a support interval. The new lower Laurent exponent is a different actual endpoint constraint from the upper x-degree in Gauss's original lemma, not a numerical parallel.
- [August exp-integral E-function critical-value reformulation](https://github.com/eliottcassidy2000/math/commit/1a4dc28092c22ede2f0380d6650b193a800eb07e) motivates centering the formal local model at a critical value rather than at zero alone. We use only the explicit local Taylor root, not any transcendence or rigidity assertion of that note.
- [Euler fixed-center graded endpoint observation](https://github.com/eliottcassidy2000/math/commit/2ebc29c54a1fbf716ee6ada63995dca25cdd13e5) separates a genuinely surviving graded component from an ambient count. Here weight −k of Q is forced by the constant bracket and all opposite weights can be discarded; this is an exact homogeneous equation, not a tournament theorem.

## Replay

The symbolic proof uses nonzero leading coefficients, not empirical degree bounds. For an independent exact recurrence test take monomial C=x^D and pure local H−c=z^N, A with two endpoint terms of degrees v and M. Ignoring nonzero common scalar denominators does not change Laurent support. Check six successive coefficients for a grid of positive k, N≥2, D and endpoints. 12,768 upper-tail and 12,768 lower-tail exact tests passed (including overlapping regimes).

```js
function replay(){let upper=0,lower=0;for(let k=1;k<=4;k++)for(let N=2;N<=5;N++)for(let D=1;D<=6;D++)for(let M=0;M<=7;M++)for(let v=0;v<=M;v++){let A=new Map([[v,1n]]);if(M!==v)A.set(M,2n);let q=new Map([[1-k-D,1n]]);for(let l=0;l<6;l++){let es=[...q].filter(([e,c])=>c).map(([e])=>e);if(!es.length)throw Error('zero');if(M>D){if(Math.max(...es)!==1-k-D+l*(M-D))throw Error('upper');upper++}if(v<D){if(Math.min(...es)!==1-k-D+l*(v-D))throw Error('lower');lower++}let i=1+l*N,r=new Map;for(let [a,ac] of A)for(let [b,bc] of q){let e=a+b-D,z=ac*bc*BigInt(N*b-i*a);r.set(e,(r.get(e)??0n)+z)}q=r}}return {upper,lower}}
return replay()
```
