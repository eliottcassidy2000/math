# The reflected CRT torsion delay has a divisor-law distribution

Use [Lagrange's exact first odd-fold criterion](https://github.com/eliottcassidy2000/math/blob/0e2e401db3189e599bcff197131585750ed0a042/research/lonely-runner-reflected-crt-off-grid-torsion-and-primitive-band.md), in the thin transition before the [consecutive-window saturation band](https://github.com/eliottcassidy2000/math/blob/8923833453a2da383e9af0d9a5a8aa69de002f57/research/ramanujan-lonely-runner-crt-consecutive-window-orbit-saturation.md). Put q=4h+1, h≥2, and take the second modulus r uniformly over one complete set of coprime classes modulo q with representatives at least 6h+4. Let D be the first displacement d for which threshold T=r+d kills the order-h reflected torsion. Throughout these displacements the rational rank is unchanged. This is a law over named second moduli, not over time or over primes.

## Exact tail

Write alpha=r⁻¹ mod q, and A=min(alpha,q−alpha) with alpha in [1,q−1]. The criterion is that D minus one is the first positive j for which the folded residue of alpha*j is odd. If A is odd, D=2. Otherwise write A=2a, 1≤a≤h. For j≤floor(h/a), the fold of 2aj is just 2aj and is even. The very next product is above 2h but below q since 2a≤2h, so its fold is odd. Hence
     
    D=2+floor(h/a) when A=2a;
    Pr(D≥t) = (2/φ(q)) #{1≤a≤floor(h/(t−2)): gcd(a,q)=1}, for integers t≥3.

The maximum h+2 occurs for exactly two inverse classes ±2. In particular the presence of a possible linear delay is not typical. The first moment for any such q is exactly
     
    E(D)=2+(2/φ(q)) Σ_(a≤h, gcd(a,q)=1) floor(h/a).

This last sum is the number of lattice points ab≤h with a coprime to q. The restriction is a real named mark for composite q and cannot simply be discarded.

## Prime first modulus: logarithmic mean, linear variance

If q is prime then half the inverse classes have D=2. The remaining half have the exact tail floor(h/(t−2))/(2h) for 3≤t≤h+2, and so
     
    E(D)=2+(log h + 2γ−1)/2 + O(h^(-1/2)),
    Var(D)=(ζ(2)/2)h + O(log²(h+1)).

For the mean, split the divisor pairs ab≤h at a or b≤floor(√h); subtract their overlap. Approximating each floor by its argument costs O(√h), and the harmonic sum gives the stated constant. For the second moment of D−2, replace each floor square by (h/a)² at total error O(h log(h+1)), and complete the inverse-square sum at error O(h) before dividing by 2h. Squaring the logarithmic mean contributes O(log²(h+1)). Thus the rank-invisible delay has rare linear outliers and grows logarithmically on average even though its smallest value occurs half the time.

The archive bridge is [the named arithmetic clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/self-reference-versus-named-arithmetic-clock.md): forgetting which inverse modulus was used retains rational rank but loses this divisor profile. The next test is to track the joint disappearance times of several torsion levels on the same inverse residue, rather than pooling several such tails independently.

## Replay

```js
(()=>{const gcd=(a,b)=>b?gcd(b,a%b):a;
let count=0;
for(let h=2;h<=130;h++){
 const q=4*h+1, hist=Array(h+3).fill(0);
 for(let alpha=1;alpha<q;alpha++)if(gcd(alpha,q)===1){
  let j=1;while(Math.min(alpha*j%q,q-alpha*j%q)%2===0)j++;
  const a=Math.min(alpha,q-alpha),d=a%2?2:2+Math.floor(2*h/a);
  if(d!==j+1)throw Error([q,alpha,d,j]);
  hist[d]++;count++;
 }
 for(let t=3;t<=h+2;t++){
  let c=0;for(let a=1;a<=Math.floor(h/(t-2));a++)if(gcd(a,q)===1)c++;
  if(hist.slice(t).reduce((a,b)=>a+b,0)!==2*c)throw Error([q,t]);
 }
}
if(count!==27778)throw Error(count);})();
```
