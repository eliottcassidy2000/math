# The last two safe-prime antipodal shells have the same rigidity

Use the [fixed-first-denominator cycle dictionary](https://github.com/eliottcassidy2000/math/blob/a8736dde10628e0a7abd9dce588d81c7e97971e3/research/erdos_straus_safe_prime_antipodal_cycle_20261213.md): for reduced residual ℓ/N with ℓ=2r+1 and r an odd prime, factor occurrences give signed log steps modulo 2r, with target r. Exclude immediate antipode steps and discard zero steps. Let t be the number of primitive-factor steps and m the number of nonidentity square steps. The prior sufficient threshold was t≥1 and t+2m≥r.

**Exact boundary:** If t≥1 and t+2m is r−1 or r−2, the walk fails **if and only if** there is one nonzero residue a modulo r such that every primitive step is ±a and every square step is ±2a modulo r. Parity lifts these signs uniquely to the corresponding primitive inverse pair and its squares modulo ℓ. This counts factors of the full residual denominator N, not only factors of a scaled denominator in a restricted Type II branch.

## Proof

Work in the odd fiber of Z/2 × F_r. Adding {0,c,−c} for c≠0 grows any nonempty set by at least two until full, since the step-c cycle fills the end vertices of each missing run. With at least three missing points, growth exactly two occurs only when the missing points form one run. A pair of unused primitive steps can always supply such a three-point set in the even fiber by taking both or neither with the appropriate signs.

1. **Different primitive inverse pairs force success.** If t is even, choose one of two unlike primitives with either sign. That seeds four odd points. Pair the remaining t−2 primitives and add the square steps. The size reaches at least min(r,4+t−2+2m)=r at t+2m=r−1. If t is odd and the primitives are not all aligned, take three including two unlike ones. Three different sign classes immediately seed six odd points. In the only other case, after rescaling they are 1,1,b with b≠±1. The odd seed includes ±1,±b and ±(2+b),±(2−b). If either new pair is zero we already win. Otherwise both new pairs cannot lie in ±1,±b: the first would force b=−3, the second b=3, impossible for r≥5; r=3 has only one sign class. Thus six seed points suffice. Pair the remaining t−3 primitives and add the squares, reaching at least min(r,6+t−3+2m)=r at t+2m=r−2.
2. **With aligned primitives, an off-axis square forces success.** Use all primitive steps as available choices and retain odd signed sums. They form an interval I of step 2a and length T=t if t is even or T=t+1 if t is odd. In both shells T+2m=r−1. If a square step c is not ±2a, add it first. For m≥1 there are at least three points outside I. Expansion by exactly two would force I to be an interval in the c-cycle too. But an interval of length 2≤T≤r−3 has a unique interval step up to sign. Indeed after rescaling to step one, shifting by d∈{1,…,r−1} loses min(T,r−T,d,r−d) points from the overlap. A loss of one forces d=±1. So the off-axis step grows by at least three; the remaining m−1 square moves fill the fiber by the two-per-step bound.
3. **Aligned profile fails.** Scale by the inverse of the common primitive log modulo 2r. The steps are now ±1 and ±2. Every signed sum has an integer lift of magnitude at most t+2m<r, so it misses the antipode.

At ℓ=11, p=13 and x=6 leave 11/78. In base-2 logs the primitive factors of 78 give 1,1 while its square step is 8≡−2 mod 10: this is the exceptional profile. But p=29 and x=10 leave 11/290 with primitive steps 1 and 7 and square step 4; the walk succeeds at the same budget. It returns 4/29 = 1/10 + 1/29 + 1/290. The obstruction concerns the one chosen first denominator, not the original conjecture.

## Replay

The signed step multisets modulo 6, 10 and 22 below check all 15,977 cases in the two shells having t≥1, with 60 aligned failures. Steps are identified up to sign and multiplicities are retained.

```js
function verify(r,gap){
 const q=2*r, types=Array.from({length:r-1},(_,j)=>j+1);let checks=0,fail=0;
 const abs=x=>Math.min((x%r+r)%r,((r-x)%r+r)%r);
 function go(start,budget,T,M,B){
  if(!budget){
   if(!T.length)return;
   checks++;
   const a=abs(T[0]), predicted=T.every(x=>abs(x)===a)&&M.every(x=>abs(x)===abs(2*a));
   const missing=!(B&(1<<r));
   if(missing!==predicted)throw Error(JSON.stringify({r,T,M,missing,predicted}));
   fail+=Number(missing);
   return;
  }
  for(let j=start;j<types.length;j++){
   const x=types[j],cost=x%2?1:2;
   if(cost>budget)continue;
   let C=B;
   for(let z=0;z<q;z++)if(B&(1<<z))C|=(1<<((z+x)%q))|(1<<((z+q-x)%q));
   go(j,budget-cost,x%2?[...T,x]:T,x%2?M:[...M,x],C);
  }
 }
 go(0,r-gap,[],[],1);return [checks,fail];
}
console.log([3,5,11].map(r=>[1,2].map(g=>verify(r,g))));
```
