# Exactly three shared singletons restore all joint Pollock residues

In the 1:3 split-center chart with Q forced divisible by powers of 7·13·127, the [five-shared-index test](https://github.com/eliottcassidy2000/math/blob/e66ea7cb2a27191a00f91866b00f1d51e3cd8684/research/erdos-pollock-shared-five-index-joint-target-obstruction.md) misses most paired target residues. Adding one more singleton does not remove all obstructions: **six shared indices reach exactly five sevenths of target pairs** at every modulus supported on the bank and divisible by 7. Adding two more does: **seven shared indices reach every pair**, at all prime powers in the bank, with a unit center. Both statements keep the zero-norm condition modulo the modulus; varying Q modulo the primes is a different relaxation. The values claimed here are residues, not prescribed exact integer heights.

## Two singletons

Use T(n)=(n³−n)/6 and O(n)=(2n³+n)/3 in the same shifted coordinates. Write S=N_O−4N_T. Let the singletons be u+v,u−v. Their sum is 2u=S−8a. At p=7 we have a=S−2u, and the tetrahedral target is
```
N_T = S + u (v²−2u²)   mod 7.
```
If u=0 only N_T−S=0 occurs. Otherwise set w=v/u. The values are u³(w²−2), with u³=±1 and w² in {0,1,2,4}. Thus precisely **N_T−S in {0,±1,±2}** works; ±3 never occurs. Every allowed value can use u and v nonzero: v/u with square 1,2 or 4 suffices. Each choice of the required cube sign has three u-values, so one can avoid the single value making a=0. The v derivative 2uv is a unit. This proves exactly the same restriction on the first digit at all higher powers of 7.

At 13 and 127 the replay below gives a smooth solution for every target pair (at least 6 and 103 center-split pairs (a,v) per target, respectively). Therefore those primes cause no further restrictions at any depth. The displayed 5/7 is exact, not an upper bound.

## Three singletons

Use u+v,u−v,n, with n=S−8a−2u, and now choose a,u,v freely. For 13 and 127 we can keep n=0 in the congruence and use the preceding two-singleton solutions. For 7 the replay gives at least 21 nonsingular triples (a,u,v) for every (N_T,S) mod 7, keeping a a unit. Lift one variable with nonzero derivative while the other digits are freely chosen. CRT combines these choices. To realize the congruence pairs by actual positive summands, take the same fixed represented norm Q=4m for all classes modulo m, with m supported on the bank, as in the [shared-five-index construction](https://github.com/eliottcassidy2000/math/blob/e66ea7cb2a27191a00f91866b00f1d51e3cd8684/research/erdos-pollock-shared-five-index-joint-target-obstruction.md). Choose sufficiently large positive representatives of the center and singletons so the resulting indices are ≥2 and all distinct. Their exact targets need not match the chosen residue representatives.

```js
for (const [p,missing,minimum,maximum] of [
 [7,14,4,16],[13,0,6,24],[127,0,103,252]
]){
 const mod=x=>(x%p+p)%p, h=(p+1)/2, c=[];
 for(let S=0;S<p;S++){
  const v0=Array(p).fill(0);
  for(let a=1;a<p;a++){
   const u=mod(h*S-4*a);
   for(let v=0;v<p;v++)
    if(mod(7*a*a-u*u-v*v) || mod(u*v))
     v0[mod(28*a**3-4*a+u**3-u+3*u*v*v)]++;
  }
  c.push(...v0);
 }
 if(c.filter(x=>!x).length!==missing ||
    Math.min(...c.filter(Boolean))!==minimum || Math.max(...c)!==maximum)
  throw Error(p);
}
const d=[];
for(let S=0;S<7;S++){
 const b=Array(7).fill(0), mod=x=>(x%7+7)%7;
 for(let a=1;a<7;a++)for(let u=0;u<7;u++)for(let v=0;v<7;v++){
  const n=mod(S-8*a-2*u), z=mod(28*a**3-4*a+u**3-u+3*u*v*v+4*(n**3-n));
  const da=mod(84*a*a-4-32*(3*n*n-1)), du=mod(3*u*u-1+3*v*v-8*(3*n*n-1)), dv=mod(6*u*v);
  if(da||du||dv)b[z]++;
 }
 d.push(...b);
}
if(Math.min(...d)!==21 || Math.max(...d)!==81)throw Error("7");
```
