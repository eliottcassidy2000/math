# Exact splitting times for repeated ruling multiplication

Following [Cauchy's marked loss kernel](https://github.com/eliottcassidy2000/math/blob/af7381bc41bfd855400c66a6dab30b6a58f987b2/research/cauchy-hodge-fermat-ruling-difference-exact-extension-loss.md) and [Shannon's all-multiple Smith ladder](https://github.com/eliottcassidy2000/math/blob/16a8b56e01ad0e8695437dbd777443c343a94f87/research/shannon-hodge-fermat-ruling-all-multiple-smith-and-marked-loss.md), here is a sharper count for the marked label: its order and the number of repeated multiplications needed before it actually splits can differ arbitrarily.

Fix a prime p. Write T_p=⊕ C_(p^a_i), h=v_p(g), n_i=min(a_i,h). Choose a coordinate of the marked class t in T_p/p^h T_p; write v_i for its p-valuation, taking v_i=n_i for a zero coordinate. Write p^s for the order of this marked class and L for the first j≥0 such that replacing the ruling by p^j times it splits the p-primary marked extension. Then
```
s = max_i(n_i−v_i),
L = max({a_i−v_i : v_i<n_i} ∪ {0}).
```
For example with g=2 and T=C₂×C_(2^a), a≥2, the three nonzero extension labels all have order two: the first summand's label splits after one doubling, and the two labels with nonzero second coordinate take exactly a doublings. Thus small order does not bound the survival of a marked bit as the comparison modulus also deepens.

## Joint distribution

For s,j≥0, the number of classes of order at most p^s and splitting after at most j multiplications is exactly
```
p ^ Σ_i [ n_i − max(0, n_i−s, min(h,(a_i−j)_+)) ].
```
This gives the complete joint law by taking two finite differences. Without the order cutoff it counts the loss fibers of the multiplier p^j: all fibers are translates of the splitting fiber. To prove it, the order bound requires v_i≥n_i−s. The p^j label vanishes in T_p/p^(h+j)T_p iff p^j t is in p^(h+j)T_p, which requires v_i≥min(h,(a_i−j)_+) on a nonzero coordinate. A zero coordinate always passes, and the latter threshold is never above n_i. Thus the independent per-coordinate counts give the product displayed. At other primes p^j is a unit, so those marked labels never change under this iteration.

## The lifetime is readable from unmarked torsion types

Although the individual marked label need not be known, T_p and the unmarked initial extension E_p determine L. Define
```
M_r = r + Σ_i min(r,a_i) − log_p |E_p/p^r E_p|. 
```
Reduction modulo p^r shows that M_r is the log order of the single relation (p^h,t) in the product of the free scalar quotient and the old torsion quotient. Thus
```
M_r=max((r−h)_+, max_i(min(r,a_i)−v_i)_+),
```
using any representative with truly zero coordinates omitted. The split case has only (r−h)_+. Taking the maximum of M_r over strict excesses M_r>(r−h)_+ gives L, or zero if no such r exists. Indeed each contributing nonzero coordinate with v_i<h attains a_i−v_i at r=a_i, when it strictly exceeds the scalar bound; any strict excess is bounded by the largest of these values. This is a read of the survival time, not recovery of the marked extension itself.

All these labels are realized on [optimal-degree complex Fermat boards](https://github.com/eliottcassidy2000/math/blob/dae06b5b7efad317ea2301aea00539bf61a7cbb0/research/heraclitus-hodge-fermat-all-marked-ruling-extensions-optimal-degree.md). No statement about the pinned deformation is used.

```js
function counts(p,A,h){
 const n=A.map(a=>Math.min(a,h)), mod=n.map(x=>p**x),total=mod.reduce((a,b)=>a*b,1),top=Math.max(...A);
 const H=Array.from({length:top+1},()=>Array(h+1).fill(0));
 const val=(x,k)=>{if(!x)return k;let t=0;while(x%p===0){t++;x/=p;}return t;};
 for(let id=0;id<total;id++){let z=id,v=mod.map((M,i)=>{let x=z%M;z=Math.floor(z/M);return val(x,n[i]);});
  const ord=Math.max(0,...n.map((a,i)=>a-v[i]));
  const life=Math.max(0,...A.map((a,i)=>v[i]<n[i]?a-v[i]:0));
  for(let j=life;j<=top;j++)for(let s=ord;s<=h;s++)H[j][s]++;
 }
 for(let j=0;j<=top;j++)for(let s=0;s<=h;s++){
  const exponent=A.reduce((z,a,i)=>z+n[i]-Math.max(0,n[i]-s,Math.min(h,Math.max(0,a-j))),0);
  if(H[j][s]!==p**exponent)throw Error([p,A,h,j,s]);
 }
}
for(let p of [2,3])for(let a=1;a<=4;a++)for(let b=a;b<=5;b++)for(let h=1;h<=3;h++)counts(p,[a,b],h);
```
