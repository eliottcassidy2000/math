# Optimal elliptic-affine repairs of a Collatz branch at every ternary depth

The best approximation of a marked forward Collatz branch by an affine map of the *inverse* cyclic group has an exact all-depth law. It is independent of the halving delays once the number of odd steps is fixed. However the optimizers cannot be chosen coherently modulo every power of three.

This extends [the first-digit rank-one repair](https://github.com/eliottcassidy2000/math/blob/b7c32dff2534ce007790f76b7110abf87a15b55a/05-knowledge/results/euclid_collatz27_pythagorean_congruent_curve_and_rank_one_clock_defect_20261212.md) and contrasts with [Ramanujan's generator-constrained three-root formula](https://github.com/eliottcassidy2000/math/blob/c3b2d8932380ecce23d42c70a8c42759d4662706/05-knowledge/results/ramanujan_collatz_inverse_table_power_correction_three_roots_20261212.md). It concerns a prescribed branch word, not how an actual integer chooses the word, and has no Collatz convergence implication.

## Exact optimum

After translating the output origin in the inverse group law x⊕y=x+y+3xy, a marked word with k≥1 odd steps has the form x↦a x in the ordinary residue coordinates, with v₃(a)=k. Fix modulus 3^r and put h=r−k−1. If h≤0, it is already a group endomorphism. If h>0, the **maximum agreement fraction** with an arbitrary affine map of the inverse cyclic group is

| Beyond-threshold depth h | Maximum agreement |
| --- | --- |
| 1 | 2/3 |
| 2m, m≥1 | 3^(-m) + 3^(-2m) |
| 2m+1, m≥1 | 2·3^(-m−1) + 3^(-2m−1) |

There are exactly 3^h optimal maps, one intercept for each permissible slope in the normalized logarithmic coordinates described below. The best fraction has square-root scale in the number of additional addresses, stronger than the typical fixed-generator agreement at large h.

## Logarithmic coordinates and the unique critical residue

Use t=log(1+3x)/log 4, which gives the inverse group exponent. The forward map in t-coordinates is

    f(t)=log(1−a+a·4^t)/log 4.

Write f(t)=a t+3^(k+1)g(t). The function g has a restricted integral power series. To see the coefficients, put L=log 4 and w(t)=f'(t)=a·4^t/(1−a+a·4^t). Then w'=Lw(1−w). Consequently f^((n))(t)=L^(n−1)c_n(w(t)) with c_1(w)=w and c_(n+1)=w(1−w)c'_n, so all c_n have integral coefficients and a factor w. Since v₃(L)=1 and v₃(w)=k, the Taylor coefficients after dividing by 3^(k+1) are integral for n≥2 and divisible by 3 for n≥4. At t=0 the quadratic and cubic coefficients reduce to w₀/2, where w₀=a/3^k mod 3. Thus

    g(t) ≡ (w₀/2)(t²+t³) as a power series modulo 3,
    g'(t) ≡ w₀ t modulo 3.

If an affine slope is not a modulo 3^(k+1), divide the error by the 3-adic valuation of its slope difference from a. The resulting unit-linear-plus-higher-order function is an isometric bijection and can agree on at most a fraction 3^(−h−1). The constant term must also vanish modulo 3^(k+1) for a permissible slope. Thus it suffices to optimize g(t)−λt=β modulo 3^h.

For each λ there is a unique critical point t_* with g'(t_*)=λ. Indeed

    g'(t) = (a/3^k)(1−a) · ((4^t−1)/3)/(1−a+a·4^t),

an isometric bijection of Z₃: the first coordinate (4^t−1)/3 is an isometry and the displayed fractional-linear change has unit determinant. The residue of t_* is r_*=λ/w₀. Modulo 3 the **values** of the residual function are given by the quadratic (w₀/2)(t²+t)−λt. At the value of t_*, there is one other root, in residue r_*+2, which is a simple root of the restricted power series. That simple root contributes one residue class modulo 3^h at every depth. A different value mod 3 contributes at most one simple root and has no critical branch.

## The critical branch is exactly quadratic

At s=t−t_* in 3Z₃,

    g(t)−λt − (g(t_*)−λt_*) = u s² (1+sU(s)),

where u is a unit and U is restricted integral. This is the one-variable form of the [p-adic Morse reduction](https://rcluckers.perso.math.cnrs.fr/prints/smf-bull-herr.pdf#page=9). For clarity, a square root of the parenthesis exists in 1+3Z₃ and is 1-Lipschitz, since the sum of two such roots is a unit. Multiplying s by that root is an isometric bijection of 3Z₃ (a difference of square-root values times s is strictly smaller than the leading difference). Thus agreement on this branch is exactly a square congruence z²=D in the ball 3Z₃.

The zero target gives 3^floor(h/2) roots modulo 3^h. A nonzero square right-hand side of valuation 2q<h, q≥1, gives 2·3^q. At even h the zero target wins, at odd h≥3 the unique best target has valuation h−1 and square unit (there is only one such residue modulo 3^h), and at h=1 only zero is available. Add the one simple root to get the displayed optimum. For each λ the best β is unique modulo 3^h, giving the claimed number of maps.

## The best repairs do not glue up the whole tower

At even h the best intercept is exactly the critical value modulo 3^h. At odd h≥3 the best intercept differs from that value by a nonzero multiple of 3^(h−1). A slope lift preserving its lower digits also preserves the lower digits of the critical point and its value. Consequently **no odd-depth optimizer with h≥3 can lift to an optimizer at the next even depth**. The even-to-odd direction does lift. If an odd-depth optimum is frozen, every affine extension to the next even depth has 1+2·3^((h−1)/2) agreeing residues, versus the unconstrained 1+3^((h+1)/2). This is a compatibility cost for the affine maps themselves, distinct from Gauss's freely relabeled versus prefix-preserving successor counts.

## Exact replay

Discrete logarithms use the inverse-delay lookup; no numerical p-adic logarithms are needed. Check every permissible slope for 54 choices of a and h through depth six, including uniqueness of the best intercept.

```js

const mod=(x,n)=>(x%n+n)%n, v=x=>{let k=0;for(;x%3===0;x/=3)k++;return k;};
const tally=[];
for(const a of [3,6,12,21,9,18,45,27,135])for(let h=1;h<=6;h++){
 const k=v(a),Q=3**(k+1),N=3**h,M=N*Q,J=new Int32Array(M),L=new Int32Array(M);
 let x=0;for(let t=0;t<M;t++){J[t]=x;L[x]=t;x=(4*x+1)%M;}
 const G=Array.from({length:N},(_,t)=>mod(L[a*J[t]%M]-a*t,M)/Q);
 for(let t=0;t<M;t+=Math.max(1,Math.floor(M/37)))if(mod(L[a*J[t]%M]-a*t,M)/Q!==G[t%N])throw Error("Lipschitz");
 let peak=h===1?2:1+(h%2===0?3**(h/2):2*3**((h-1)/2));
 for(let c=0;c<N;c++){
  const count=new Int32Array(N);
  for(let t=0;t<N;t++)count[mod(G[t]-c*t,N)]++;
  let n=0, best=0;for(const t of count){if(t>best)best=t;if(t===peak)n++;}
  if(best!==peak||n!==1)throw Error(JSON.stringify({a,h,c,best,peak,n}));
 }
 tally.push([a,h,peak,N]);
}
console.log({profiles:tally.length,standard:tally.filter(([a])=>a===6).map(([,h,p,N])=>[h,p,N])});

```
