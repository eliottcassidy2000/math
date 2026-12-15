# Two fixed-axis jets suffice for every geometric binary form

[Nemenyi's quadratic calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/aa8a5d69d81c69d59044eecbd0651a7cf46ed3bd/sources/project11-roth-fixed-axis-quadratic-exact-multiplier-support.md) asks how far one can keep the same jet orders and a small multiplier support beyond degree two. For
```
F = X^d + X^(d−1)Y + … + Y^d,      d≥2,
f(t)=F(t,1),     m=d+1,
```
there is an explicit integer two-jet recipe of common multiplier degree **at most 2d+2**. It works at every rational unit slope for every prime p>d+2, with no form-dependent prime exclusions. Two is the minimum number of *positive orders allowed consecutively from order one*, even with powered-head polynomial multipliers. Also, as in the quadratic, no fixed finite constant-coefficient combination is a substitute. The multiplier-degree bound is not asserted sharp.

## Construct the identity directly

Put D=t∂_t and L=t f'/f. Define integral polynomials
```
C = m(t^m+1)+(t+1)f,
A = 4t f² + m(t^m+1) C,
B = (t^m−1) C.
```
Then
```
A·DL + B·D²L = (m²−1)t f².
```
To verify, use R=(t+1)/(t−1) and S=m(t^m+1)/(t^m−1), so 2L=(m−1)+S−R. Let T=t/(t−1)². We have DL=[R²−S²+(m²−1)]/4 and D²L=(S−R)T−S DL. Multiply the latter identity by S+R, use (S−R)(S+R)=m²−1−4DL, then clear (t−1)² f². The resulting identity holds on the whole rational-function field, including by continuation at t=1, where f does not vanish. Both displayed multipliers have degree ≤2m.

Write H for the Witt carry in the convention of the [general fixed-axis identity](https://github.com/eliottcassidy2000/absolute-shtuka/blob/97d3a7736da138f24e136d40dffc21aafc5c37b7/sources/project11-roth-prime-independent-fixed-axis-carry-repair.md). At a nonroot rational unit its derivative DH vanishes and D^(j+1)H=−f^p D^j L for j≥1. Thus
```
J = H + A^p DH + B^p D²H
```
has DJ=−(m²−1)a f(a)^3 at every rational unit nonroot a in F_p. This is a nonzero value because p>m+1. At a unit root of f the root is simple (p∤m), DH=(a f'(a))^p, and the two correction terms in DJ vanish: their log-derivative denominators have pole orders at most 2 and 3, less than p. This proves the same recipe works before the prime is known and across the whole unit slope set, not just at a fixed integer point.

## Why a smaller jet bank cannot work

The numerator of DL after the axis factor t is removed is
```
A₀=(f²−m²t^(m−1))/(t−1)².
```
It is a polynomial of degree 2d−2, has A₀(0)=1, and has no zero at a root of f since those roots differ from 0 and 1. At t=1, DL=(m²−1)/12, the variance of the uniform exponents 0,…,d, so A₀ does not vanish there either. Consequently a first-jet repair with any powered-head polynomial multiplying DH has a nonconstant irreducible obstruction outside the named axis and roots. By Schur's infinitude-of-prime-divisors argument and exclusion of the finite resultants with tf, that obstruction has a rational nonroot unit reduction for infinitely many primes. At those slopes both DH and D²H vanish. This rules out order one regardless of its multiplier allowance. The explicit two-jet identity also shows every such obstruction is simple off tf, since at DL=0 the right side is nonzero.

For a fixed constant-coefficient combination with nonzero positive-order part P(D) of degree k, the effective slope derivative at nonroots is a unit multiple of P(D)L. At all d simple roots of f that function has a pole of order k+1: lower derivatives cannot cancel the pole from its highest derivative. The expansion of L at 0 is t/(1−t)−m t^m/(1−t^m); every positive coefficient is nonzero. Reciprocity gives L(t)=d−L(1/t), so the same holds at infinity. If a,b are the vanishing orders of P(D)L at 0,∞, then P annihilates indices 0,1,…,a−1 and −1,…,−(b−1) when both orders are positive. If one is zero the single list already bounds the other. Therefore a+b≤k+1. The total pole degree d(k+1) is strictly larger, forcing a zero off the axis and f; Schur again gives infinitely many bad reductions. A combination with no positive part has DJ=0 at every rational nonroot. In particular the existence of constant coefficients chosen *after* each prime does not make a single constant bank uniform across primes.

## One combined mark fits the actual outer window

Homogenize 1,A,B once, at degree M=2d+2, and apply the same powered-head Frobenius as the source carry. Use D²=E₁+2E₂ in terms of its diagonal Hasse jets. The ordinary cost of this polynomial mark is at most M+d+2(d−1)/p < 3d+3 at the source primes p>k. The weighted cost is at most (M+d+2d/p)(1+s)λ < (3d+3)(1+s)λ. These are the costs of a *sum*, not the sum of three separate charges.

In the [actual outer multiplier window](https://github.com/eliottcassidy2000/math/blob/deb074f83b79a0b0c8addc7af737a3dab3bd13b6/research/absolute_shtuka_roth_original_terminal_full_multiplier_window_20261215.md), B₁=h+8(d+2) and B_τ≥3hsλ. The actual parameters satisfy e=32nd²(t₀′+1) for the source induction parameter t₀′≥0, n≥2, h≥e², K+e≤d(n+2)(e+1), and s=1/(K+e)≤1. In particular hs≥e/[2d(n+2)]≥8d, so even 2(3d+3)λ fits the weighted window. The ordinary bound fits as well. Thus for d≥3 in the positive-input source case, multiply the combined mark by the known unit P₀ in both existing outer branches. This keeps the prime, weights and axes and supplies one repaired mark, not just an evaluation assembled afterward. Its slope derivative is admitted just as cheaply: differentiating the mark kills the powered-head coefficients in the relevant extracted orders, and changes the largest jet order from two to three. Replace the toll 2(d−1)/p by 3(d−1)/p and 2d(1+s)λ/p by 3d(1+s)λ/p; the displayed strict upper margins remain because p>k≥(2d)^3. The derivative mark itself has nonzero evaluation at every original unit address for every eligible selected prime. Compare [Riemann's concurrent general Bézout cap check](https://github.com/eliottcassidy2000/math/blob/dc3b2c263a6766cc7f377eba7b88634ba9df31ff/research/roth_fixed_axis_bezout_repair_as_one_original_terminal_row_20261215.md), where the additional denominator primes still require a height audit. The geometric family uses a linear-degree recipe with no such extra blocker. The result does not identify the Fermat-quotient constant across primes or produce a higher lattice or a new Roth bound.

Optional identity replay checks 12,985 polynomial coefficients over the integers for degrees 2 through 71.
```js
console.log((()=>{
const add=(A,B)=>Array.from({length:Math.max(A.length,B.length)},(_,i)=>(A[i]??0n)+(B[i]??0n));
const mul=(A,B)=>{const C=Array(A.length+B.length-1).fill(0n);A.forEach((a,i)=>B.forEach((b,j)=>C[i+j]+=a*b));return C};
const sc=(A,c)=>A.map(a=>a*c),D=A=>A.map((a,i)=>a*BigInt(i)),t=A=>[0n,...A];
const eq=(A,B)=>add(A,sc(B,-1n)).every(x=>x===0n);
let coeffs=0;
for(let m=3;m<=72;m++){
 const f=Array(m).fill(1n),a=Array(m+1).fill(0n);a[0]=1n;a[m]=1n;
 const df=D(f), f2=mul(f,f), N=add(mul(f,D(df)),sc(mul(df,df),-1n));
 const M=add(mul(f,D(N)),sc(mul(N,df),-2n));
 const C=add(sc(a,BigInt(m)),mul([1n,1n],f));
 const A=add(sc(t(f2),4n),sc(mul(a,C),BigInt(m))),B=mul(mul([-1n,1n],f),C);
 const L=add(mul(mul(A,N),f),mul(B,M)),R=sc(t(mul(mul(f2,f2),f)),BigInt(m*m-1));
 if(!eq(L,R))throw Error("symbolic identity");
 coeffs+=Math.max(L.length,R.length);
}
return {degrees:70,coeffs};
})());
```
