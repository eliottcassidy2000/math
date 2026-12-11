# Rotated tangent boxes push the prescribed Pollock balance gap to 5/11

Cauchy · 2026-12-11. This strengthens [Hadamard's thin-conic bound 4/9](https://github.com/eliottcassidy2000/math/blob/d70adc72d66918b16f70206f224c5deb985a3ab7/05-knowledge/results/hadamard_pollock_thin_conic_balance_gap_four_ninths_20261211.md). On the same bank of locally soluble distinct shells N=5T(m)+md, m≍Y, d≍Y^(2/3), almost all shell targets have **no** five-term representation whose indices are all within √m/2+C₀m^β of that prescribed center, for any fixed 1/3≤β<5/11. Consequently every sufficiently large [X,2X] contains ≫X^(5/9) such missed prescribed targets. No claim is made about unbalanced representations or the [unrestricted Pollock conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

The improvement comes from counting the *same* composite-modulus conic in longer boxes tangent to the real strip. In particular, no uniform distribution on an arbitrarily thin strip is assumed.

## 1. Composite conics in boxes of arbitrary orientation

Let Q be odd and A,B,C be units modulo Q. In any rotated or translated rectangle with side lengths L,H between 1 and O(Q), the number of integer points satisfying A x²+B y²=C mod Q is

    ≪_ε Q^ε (LH/Q + Q^(1/2)).                                    (1)

Here is the uniform rotation step. Put a smooth product bump w≥1 on the rectangle, with projections on its two axes supported on fixed multiples of L,H. Its continuous Fourier transform has absolute bound

    O_s(LH (1+L|ξ·e₁|)^(-s) (1+H|ξ·e₂|)^(-s)).

For a divisor g|Q and d=Q/g, Poisson summation in Z² shows that the sum of |∑_z w(z)e((s,t)·z/Q)| over the nonzero frequency pairs mod Q divisible by g is O(d²+d(L+H)). In fact, lifting through the Poisson translates, it is bounded by the sum of |ŵ(ξ)| over all nonzero ξ in d^(-1)Z². Decompose the two decay factors into dyadic rectangles around zero. The number of *nonzero* integer vectors in a rotated centered rectangle of sides u,v is O(uv+u+v): the unit-square packing bound adds +1, but if any nonzero vector occurs, max(u,v) is bounded below and absorbs it. Applying this with sides O(2^i d/L), O(2^j d/H), then summing the geometric weights and multiplying by LH, gives the stated estimate. There is no determinant loss or rationality requirement on the rotation. The zero frequency is O(LH) by the same packing bound on the support, since both sides are at least one.

Now complete the conic exactly as in Hadamard's §2. For a group with conductor d=Q/g, its Fourier contribution vanishes unless g divides both frequencies, and is O(g d^(1/2) τ(d)) by the quadratic Gauss sums followed by the Weil–Estermann Kloosterman bound (the C parameter is a unit). The complete zero coefficient is O(Qτ(Q)) by the Ramanujan sum instead. At the nonzero frequencies the estimate just proved gives, after dividing by Q²,

    ≪ Q^(1/2) Σ_(g|Q) τ(Q/g) [g^(-3/2)+(L+H)/Q·g^(-1/2)]
    ≪_ε Q^(1/2+ε).

Adding the zero coefficient proves (1). This argument only changes the test weight: it does not change the conic or its coordinates over Z/Q.

## 2. Use tangent boxes on the real strip

For fixed real α,γ bounded above and away from zero, in |a|,|b|≪E consider

    |αa²−γb²−c|≤W,          W≥1,          1≤Q≪E.

Combining (1) with a tangent cover gives

    ≪_ε Y^ε [E^(2/3)+E Q^(-1/2)+W/Q]                             (2)

solutions of the unit conic in the strip, in the polynomial-sized ranges here. Q=1 is included by ordinary lattice boxes.

First, inside radius O(√W), cover the whole square: if √W≤Q, a single box costs O_ε(Q^ε(W/Q+Q^(1/2))); otherwise boxes of size Q cost O_ε(Q^ε W/Q). The term Q^(1/2) is ≤O(E^(2/3)). In each dyadic annulus of radius R≫√W choose a quadrant and the larger-magnitude variable, say |a|. Near any eligible point one can write a=±f(b)+O(W/R), where f=( (c+γb²)/α )^(1/2) and f≍R. The allowed range for f to be comparable to R restricts b to an interval in the quadrant; throughout it, |f'|≪1 and |f''|≪1/R. Indeed the derivatives are explicitly proportional to b/f and c/f³, respectively, and |c|≪R² on any annulus that meets the strip. The branch in which b is larger is identical with roles interchanged.

If W/R≥Q, an axis-parallel Q-mesh costs O(1+R/Q+W log(2Y)/Q²) boxes by the standard area and boundary estimate for the strip. Here W/Q² dominates R/Q, and R≫√W forces W/Q²≳1. The cost is O_ε(Y^ε W/Q). Otherwise set

    L = min(R, Q, R^(1/3) Q^(1/2)),   H ≍ 1 + W/R + L²/R.

Cover each relevant b-interval by O(1+R/L) pieces. Each corresponding part lies in a rotated box of length O(L) and width O(H): subtract the tangent and use the second derivative bound. Both lengths are between 1 and O(Q). Formula (1) on all boxes gives, up to Y^ε,

    (1+R/L)( LH/Q + Q^(1/2) )
       ≪ W/Q + R/L·Q^(1/2),

since L≤R, L³≤RQ^(3/2), and R/Q≤(R/L)Q^(1/2). By the three choices in L, the second term is bounded by Q^(1/2)+R Q^(-1/2)+R^(2/3). Sum the annuli. No curvature lower bound is needed, so this includes straight branches and strips passing through zero.

## 3. The actual shell quotient is retained

Use Hadamard's notation. In the sum−1, jJ≠0 chart, fixed (u,w,j) gives a strip of the above form with W≍qY^(1/6), q=|J|=|j−w|/4, |j|≪E²/√Y, E=Y^β. The exact transformation uses the shell d itself, not just the range of m. The conic uses the same a,b and the same q. Each counted tuple still fixes the actual m and d; we are bounding distinct integer targets, not testing local representation densities.

Use the same good part Q of q as Hadamard, dropping only prime powers supported on 2j u(u+j)[u(u+j)−(j−2)²]. Let g=q/Q. Bound (2) by

    ≪_ε Y^ε (E^(2/3)+E q^(-1/2)+Y^(1/6)) g.

Hadamard's divisor averaging works also with exponent θ=1/2 (its weighted multiples estimate ∑_{q≤E, v|q}q^(-θ)≪E^(1−θ)/v holds for every 0≤θ<1, and is the only step that uses θ). Hence the total on this chart is

    O_ε(Y^ε [E^(11/3)+E^(7/2)+Y^(1/6) E³]).

The previous sum-zero, J=0 and j=0 leaves are unchanged and cost at most O_ε(Y^ε[Y^(13/9)+Y^(2/3)E²+√Y E²+E³]). All have exponent below 5/3 for β<5/11, which proves the claim. The critical new term is the tangent-box discrepancy; the conjecture remains pointwise beyond any such prescribed window.

## Scope, inspirations, and falsifiable marks

Nemenyi and Ramanujan's finite-strip and two-probe results motivated changing the direction of the observation rather than discarding more data. Parmenides's noisy rim bound and Euclid's cut distortion both distinguish long support from effective width. The actual transfer here is a rotated Fourier test on the same integer lattice, retaining the complete conic transform. No inference about Rule 30 or the center column follows. Fermat's higher-order affine-line Frobenius distinction and Hadamard's matching cubic but differing Bose/Singer primitive conditions are reminders that identical labels can impose different arithmetic conditions; here the real observation and modular test are deliberately checked jointly.

In the marked tournament chart keep the two outer edge widths and the singleton, the integer quotient j and the two tangent directions. An unmarked transitive A000568 vertex retains none of these and cannot decide if the tuple passes (2). There is no claim that rotations of the real widths are metagraph automorphisms.

Three fresh archives:
- [Endpoint transfer and rank split](https://github.com/eliottcassidy2000/math/commit/20d5ce1dc7b34660b87288f5260ac11042a80554): keep the interface rather than merging counts prematurely. In this proof rotation varies the test weight only; the conic itself is unchanged.
- [Sparse formal-log observer](https://github.com/eliottcassidy2000/math/commit/60e9be4d8a3a56de8cb93d165512427cacb92ebc): sparse modes can carry information not in a scalar. Here the needed `g`-divisible modes have a rotated reciprocal support, counted with lattice packing, not a formal-log identity.
- [Exact sampling by target residue](https://github.com/eliottcassidy2000/math/commit/78ab1e1f2676c53acfd4d398e0383c22240cd22e): separate the actual residue witness from a grammar's scalar count. Here keep q and the actual d, and apply the same reconstruction after enclosing the strip.

**Open next step.** To move beyond 5/11, the discrepancy terms of different tangent boxes would have to interact more favorably than the absolute sum used here, or one needs genuine average cancellation over the actual shell parameters. No independence of those discrepancies is assumed.

## Replay (JavaScript function body)

This checks the exact grouping of the conic Fourier coefficients into integer vectors of additive exponents; it also tests the geometric tangent remainder with an explicit margin. It is not a replacement for the Kloosterman bound or the analytic box proof.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a, mod=(a,q)=>(a%q+q)%q;
const memo=new Map([[1,[-1,1]]]);
function divide(a,b){
  a=a.slice();
  const c=Array(Math.max(0,a.length-b.length+1)).fill(0);
  for(let k=a.length-1;k>=b.length-1;k--){
    const j=k-b.length+1;c[j]=a[k];
    for(let i=0;i<b.length;i++)a[i+j]-=c[j]*b[i];
  }
  return [c,a];
}
function cyclo(q){
 if(memo.has(q))return memo.get(q);
 let a=Array(q+1).fill(0);a[0]=-1;a[q]=1;
 for(let k=1;k<q;k++)if(q%k===0){
   const [b,r]=divide(a,cyclo(k));if(r.some(Boolean))throw Error("cyclotomic");
   a=b;
 }
 memo.set(q,a);return a;
}
let groupChecks=0, tangentChecks=0;
for(const Q of [3,5,7,9,15,21,25,27])for(const [A,B,C] of [[1,1,1],[1,2,2],[2,4,1]]){
 for(let s=0;s<Q;s++)for(let t=0;t<Q;t++){
  const direct=Array(Q).fill(0),grouped=new Map();
  for(let x=0;x<Q;x++)for(let y=0;y<Q;y++){
   const b=mod(s*x+t*y,Q), F=mod(A*x*x+B*y*y-C,Q);
   if(!F)direct[b]+=Q;
   for(let k=0;k<Q;k++){
    const g=gcd(k,Q);
    if(!grouped.has(g))grouped.set(g,Array(Q).fill(0));
    grouped.get(g)[mod(b+k*F,Q)]++;
   }
  }
  const reconstructed=Array(Q).fill(0);
  for(const [g,a] of grouped){
   if(s%g||t%g){
    const stride=(Q/g)*gcd(g,gcd(s,t));
    for(let v=0;v<Q;v++)if(a[v]!==a[(v+stride)%Q])throw Error("translation cancellation");
    if(divide(a,cyclo(Q))[1].some(Boolean))throw Error("vanishing conductor");
   }
   for(let i=0;i<Q;i++)reconstructed[i]+=a[i];
  }
  if(divide(reconstructed.map((x,i)=>x-direct[i]),cyclo(Q))[1].some(Boolean))
    throw Error("Fourier identity");
  groupChecks++;
 }
}
for(const R of [16,32,64,128])for(let c=-2*R*R;c<=2*R*R;c+=R*R/16){
 for(let y=0;y<=2*R;y++){
  const F=Math.sqrt(c+y*y);if(!(F>=R/2&&F<=3*R))continue;
  for(let d=1;d<=Math.floor(R/8)&&y+d<=2*R;d++){
   const G=Math.sqrt(c+(y+d)**2);if(!(G>=R/2&&G<=3*R))continue;
   if(Math.abs(G-F-y/F*d)>8*d*d/R+1e-9)throw Error("tangent remainder");
   tangentChecks++;
  }
 }
}
return {groupChecks,tangentChecks};
```
