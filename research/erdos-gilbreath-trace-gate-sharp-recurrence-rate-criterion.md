# Exact criterion for attaining the slowest trace-gate path rate

Let α generate F_(2^m)^×, with m≥2, and put γ=1+α. In the [one-phase trace graph](https://github.com/eliottcassidy2000/math/blob/8cfa388139c423cb9b7f9a3fd03daa93c14def40/research/erdos-gilbreath-trace-gate-one-phase-path-spectrum.md), the two moves multiply by γ and γ/α, and the gate at phase u is Tr(u). Write q=2^m−1 and g=log_α γ. The minimum active-visit cycle mean is exactly **1/m if and only if**

    mg mod q belongs to {0,1,…,m}.

Otherwise it is at least **2/(2m−1)**. More strongly, in the latter case two consecutive gaps of length m between active visits are impossible on any path. This sharpens the [recurrence-length first-drop bound](https://github.com/eliottcassidy2000/math/blob/036ebd3d94f30adb700dc0955e78b8647c347a25/research/gilbreath-periodic-gate-linear-complexity-sharp-first-drop.md) by distinguishing a zero run that can occur once from one that can repeat indefinitely.

## Every longest gap runs between two explicit phase sets

Use θ for the unique nonzero element satisfying Tr(θ α^i)=0 for 0≤i≤m−2. The trace pairing is nondegenerate (for u≠0, multiplication by u is invertible and trace is not identically zero); the span of 1,α,…,α^(m−2) has codimension one, so θ exists and is unique.

A longest possible gap runs from an active start u_0 to an active end u_m, with the m−1 interior phases zero under trace. At time t let l_t count the uses of γ/α, and put j=l_(m−1). For 1≤t≤m−1,

    u_t = (u_0 γ α^(−j)) · γ^(t−1) α^(j−l_t).

The second factors, viewed as polynomials (1+X)^(t−1) X^(j−l_t) evaluated at α, have degree at most m−2 and distinct orders of vanishing t−1 at X=1. They are a basis of the subspace spanned by 1,α,…,α^(m−2). Thus all the required zero gates occur exactly when u_0 γ α^(−j)=θ. If e∈{0,1} is the final move's contribution to the left-move count, the endpoints are therefore

    u_0 = θ γ^(−1) α^j,    u_m = θ γ^(m−1) α^(−e).

Neither endpoint can be zero under trace: either would create m consecutive zero gates, ruled out by the full basis result. Conversely every j∈{0,…,m−1} and either final move e can be realized by a direction word. The directed graph of maximal gaps is therefore the **complete set of edges from m specified sources to two specified targets**, not an unrestricted graph on q states.

There is a shared source and target exactly when γ^m=α^(j+e), giving the congruence test. A shared vertex has a maximal-gap loop, attaining 1/m. If there is no shared vertex, a length-m gap cannot be followed by another one. In a cycle with active visits the average gap is then at most (m+(m−1))/2, proving the improved lower bound. This does not say that the nonlinear height process attains either asymptotic slope.

## Replays and the 1,023-site comparison

The [1,023-site certificate for X^10+X^3+1](https://github.com/eliottcassidy2000/math/blob/68271bec08dc7c960c5eaff91d3fc7ed2cbcac94/research/cauchy-gilbreath-primitive-trace-path-cooling-certificate.md) gives rate 15/67 for that particular gate. On the same board, primitive coefficient masks 1293 and 1413 have rates **1/10**, because mg mod q equals 3 and 7. An independent full cycle-mean census at m=9 and m=10 agreed with the congruence test for all 48 and 60 primitive polynomials respectively. At degrees 6, 8 and 12 no primitive polynomial attains the recurrence lower bound. This is about trace models and does not prove that prime-derived gates have a matching certificate.

In the following replay p is the polynomial's binary coefficient mask, including its leading bit. For m=2,…,12 the counts attaining 1/m are 1,2,2,2,0,4,0,2,2,2,0.

```js
function test(m,p){
 const n=(1<<m)-1,X=x=>((x<<1)>>m)?(x<<1)^p:x<<1;
 const seen=new Uint8Array(n+1);let g=-1,a=1;
 for(let i=0;i<n;i++){if(seen[a])return null;seen[a]=1;if(a===3)g=i;a=X(a);}
 if(a!==1)return null;
 return (m*g)%n;
}
const out={};for(let m=2;m<=12;m++){out[m]=[];for(let p=(1<<m)+1;p<(1<<(m+1));p+=2){const r=test(m,p);if(r!==null&&r<=m)out[m].push([p,r]);}}
console.log(out);
```
