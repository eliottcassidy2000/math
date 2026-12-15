# Exact wheel-prime dilation profiles for the mod-five tent

[Shannon established the first-crossing laws at 11 and 13](https://github.com/eliottcassidy2000/math/commit/44ff6ab1d02673999894daf7936aa3b105f69923). Using the [minimal nine-word all-scale library](https://github.com/eliottcassidy2000/math/commit/1afcafb8fbad0f606092795747baf3848a62160c), here is the full profile for primes 3,5,7,11,13 dividing the wheel period L=15015. Assume p does not divide s.

## Exact dropping identity and equality frequencies

Let F_{-p}(s) minimize the admissible span with only the p-wheel deleted. Then
`F(ps)=p F_{-p}(s)<=pF(s)`.
Indeed a translation at scale ps must be p times an integer (the p-wheel is now full-scale), and dividing all half-gaps by p gives a bijection with shapes at scale s satisfying every non-p wheel. Thus equality means that dropping just the p-wheel does not improve the optimum.

For every s>=16017 the equality test depends only on s mod L. Its exact counts among p-coprime scale residues are:

|p|3 does not divide s: equal / eligible|3 divides s: equal / eligible|Overall fraction|
|---|---:|---:|---:|
|3|0 / 10010|—|0|
|5|2002 / 8008|3003 / 4004|5/12|
|7|5720 / 8580|3575 / 4290|13/18|
|11|9100 / 9100|4550 / 4550|1|
|13|9240 / 9240|4620 / 4620|1|

For p=3, under stable formulas pF(s)−F(ps)=36s plus a periodic correction, so it is strictly positive throughout s>=16017: even the crude lower bound subtracting 26L is positive there. The finite replay finds no equality at smaller coprime scales either. For p=5,7,11,13 the two slopes coincide after scaling, so the stable comparison is exactly periodic, without further slope terms.

The eventual equality verdict applies with **no finite overrides** for p=3,5,13. For p=7, override eventual equality to strict at s in {1,2,3,11,13,16,22,26,39,143,176,208,286,2288}, and override eventual strictness to equality at 121 and 1573. For p=11 there are exactly Shannon's six strict scales 3,7,21,39,91,273.

## Finite certificate

Use the q-wheel masks from the [1024-word exact cutoff replay](https://github.com/eliottcassidy2000/math/commit/dd5910dd30471adb845ffadbf17bdac3e2e587b7). For every s mod L keep one table of least admissible translation per word in a nine-word library, for instance {87,155,171,211,812,936,808,83,170}. If a word is infeasible its translation is infinity. The evaluation to reproduce the table is:
```js
const F=s=>Math.min(...library.map(w=>2*(s*T[w]+13*M[w][s%15015])));
for (const p of [3,5,7,11,13]) {
 let hit=[0,0], total=[0,0], flips=[];
 for(let r=1;r<15015;r++) if(r%p){
  const s=r+3*15015, j=+(s%3===0);
  total[j]++; hit[j]+=Number(F(p*s)===p*F(s));
 }
 for(let s=1;s<=16016;s++)if(s%p){
  const t=s+3*15015, actual=F(p*s)===p*F(s);
  if(actual!==(F(p*t)===p*F(t)))flips.push([s,actual]);
 }
 console.log(p,hit,total,flips);
}
```
The library can be used on both sides of the equality test because each evaluation is in the original full wheel; no claim is made that it also spans the deleted-wheel minimizers for arbitrary modified wheel data. These are exact admissibility computations, not a dilation property of actual prime packets.
