# A Farey law for the small honeycomb clearance detours

The [cyclic strain program](./gauss_two_stretch_penny_clearance_cyclic_program_20261211.md) and the seminar's routing identity make the linear area surcharge a marked detour in a two-generator cyclic graph. [Riemann's winding decoder](./riemann_honeycomb_clearance_winding_gcd_exact_20261211.md) solves every individual detour; [Hadamard](./hadamard_two_stretch_clearance_forbidden_contact_arithmetic_20261211.md) determines the worst of them. This note counts the lower tail exactly at prime widths, where the mod-prime projection keeps small primitive fractions distinct.

For a prime width n≥7, let r=2,…,n−2 and s=n−r. For an integer L≥2 with L<n−2 and (L−1)(L−2)<n, the exact number of ordered registries whose forbidden-contact detour D is at most L is
```
# {r : D≤L} = 2 + sum_(u=2)^(L−1) φ(u) − 1_(L≥4).
```
In particular the exact mass at a length L≥5 in this range is φ(L−1). For fixed 0<x≤1 and a uniformly chosen registry along primes,
```
Pr(D ≤ x sqrt(n)) → 3x²/π².
```
The theorem describes only the low tail, not its continuation beyond the first collision scale. In particular it implies liminf E[D]/√n≥1−1/π² by integrating the survival probability up to one.

## Why the small fractions give the histogram

Translate the deleted arc to 0→r+1, and multiply by −(r+1)^−1 modulo n. The target is −1, the forbidden down move is −1 at residue zero, and the other move is +c for c=r/(r+1) modulo n represented in [0,n−1]. The parameter c ranges bijectively over all residues except 0,1,1/2 (the corresponding exclusions are r=0, the missing Möbius value, and r=1; r=−1 is the pole).

Any legal route starting at 0 has a nonnegative integer lift (a −1 move cannot cross zero downwards). If a counts its up moves and b its down moves, it reaches kn−1, k≥1, so ac≡b−1 (mod n) and a+b≤L. Conversely these counts with positive winding imply that a route of length *at most* a+b exists: remove one up and c down moves until b<c, then take the first up, all down moves while positive, and all remaining up moves. The lift is below n during that down segment, so it is legal.

If b=0, we get the L distinct candidates −1/a, 1≤a≤L. They all have positive winding. If b=1, the congruence gives the excluded c=0. If b≥2, reduce t/a=(b−1)/a to lowest terms, without worsening the length. This must be a positive primitive fraction t/a with a≥2, t≥1, a+t≤L−1. Indeed if a=1 after reduction, then the value is a positive small integer and the congruence forces ac=b−1 for the original counts too, giving winding zero. Conversely for a reduced positive fraction with a≥2 the congruence cannot be integer equality. Its divergence ac−t is greater than −n at these sizes, so it is a positive multiple of n. This is precisely the part of the Farey chart that survives removing the lift boundary.

Two different positive fractions in this set cannot give the same residue: their nonzero cross determinant has absolute value at most (L−2)²<n. A positive fraction t/a and a negative fraction −1/j would require n to divide jt+a≤L(L−3)+2=(L−1)(L−2), also impossible. Two different negative fractions are distinct by their small denominators. The exceptional residue 1/2 appears once exactly when L≥4 (the fraction 1/2); under L<n−2 it cannot arise from a negative fraction, and otherwise the same determinant bounds exclude an earlier positive representative. Neither c=0 nor c=1 survives.

At a fixed positive coordinate sum u=a+t there are φ(u) primitive pairs, and exactly one has a=1. Summing the positive count and adding the L negative fractions gives the stated expression. The limiting formula follows from the elementary totient sum ∑_(u≤L) φ(u)=3L²/π²+O(L log L), obtained by Möbius inversion from the count of coprime positive lattice points in a square. All calculations are at prime n, so none asserts an identical count for split widths with nonunit marked steps.

## If both registry orders are available

Let D_* be the better of the (r,s) and (s,r) detours. The swap acts on c by the fractional-linear involution c↦c/(2c−1). In the same two fraction charts it has a simple action: t/a maps to t/(2t−a), and −1/j maps to 1/(j+2). If L≥4 and 3L²<n, cross determinants with the transformed fractions are strictly less than n in magnitude (numerators have magnitude at most L and denominators at most 2L; the elementary bound 3L² suffices). Thus each intersection between the two events must already be a rational equality.

Besides 2(L−4) mixed positive-negative fractions from j≤L−4, the intersection consists of positive coprime (t,a) satisfying
```
a≥2,  2t−a≥2,  t+a≤L−1,  3t−a≤L−1.
```
Neither fraction has both orders negative. The excluded pole 1/2 is not in the intersection. The positive region in coordinates (t,a−t) has area L²/6+O(L), from |a−t|≤t and 2t+|a−t|≤L with bounded endpoint changes. Möbius inversion on this fixed polygon gives L²/π²+O(L log L) primitive points. In particular
```
# {ordered r : D_*≤L} = 5L²/π² + O(L log L),
Pr(D_* ≤ x sqrt(n)) → 5x²/π² for 0<x≤1/√3.
```
Thus the marked chart and the better of both charts see coefficients 3 and 5 rather than 3 and 6: the overlap survives at the quadratic scale. This complements [Riemann's sharp square-root worst bound when the registry can be chosen](https://github.com/eliottcassidy2000/math/commit/9f615b57d63d5b5c11af517f716398fb1d5d3e78).

## Exact replay by graph search

```js
let checks=0, registries=0, swapChecks=0;
function gcd(a,b){return b?gcd(b,a%b):a}
for(let n=7;n<=401;n++)if(Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(p=>n%p)){
 let hist=Array(n).fill(0), lengths={};for(let r=2;r<=n-2;r++){
  const q=[0],d=Array(n).fill(-1);d[0]=0;
  for(const u of q)for(const k of u===0?[-r]:[-r,r+1]){
   const v=(u+k+n)%n;
   if(d[v]<0){d[v]=d[u]+1;q.push(v);}
  }
  hist[d[r+1]]++;lengths[r]=d[r+1];registries++;
 }
 for(let L=2;(L-1)*(L-2)<n&&L<n-2;L++){
  let expected=2-Number(L>=4);
  for(let u=2;u<=L-1;u++)for(let j=1;j<u;j++)expected+=+(gcd(j,u)===1);
  const count=hist.slice(0,L+1).reduce((a,b)=>a+b,0);
  if(count!==expected)throw Error([n,L,count,expected].join());
  checks++;
  if(L>=4&&3*L*L<n){
   let inter=2*(L-4);
   for(let t=1;t<=L;t++)for(let a=2;t+a<=L-1;a++)
    if(2*t-a>=2&&3*t-a<=L-1&&gcd(t,a)===1)inter++;
   const got=Object.keys(lengths).filter(r=>Math.min(lengths[r], lengths[n-r])<=L).length;
   if(got!==2*expected-inter)throw Error([n,L,got,inter].join());
   swapChecks++;
  }
 }
}
console.log({checks,registries,swapChecks});
```
