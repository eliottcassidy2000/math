# An antipodal walk certificate for a fixed Erdős–Straus denominator

Fix a proposed first denominator x in the [Erdős–Straus equation](https://doi.org/10.1017/S1446788712000468), and suppose the remaining fraction in lowest terms is ℓ/N, with ℓ an odd prime. Then the question of completing with positive denominators y,z is exactly an antipodal reachability problem on the cycle with ℓ−1 vertices. The vertices are discrete logs modulo ℓ; each prime factor occurrence of N gives one signed step or a skip. This gives a sharp threshold based solely on two factor counts for safe-prime residuals. It does not prove the original conjecture.

## Exact translation

Choose a primitive root g modulo ℓ. A prime factor P of N, counted with multiplicity, supplies a step a=log_g(P) modulo ℓ−1. At each layer take +a, −a, or 0. The reachable target is (ℓ−1)/2 from start 0. To prove this, factor the equation as

    (ℓy−N)(ℓz−N)=N².

The two factors are positive whenever the reciprocal equation holds with positive y,z. Conversely a positive divisor d of N² with d≡−N mod ℓ gives a solution because N²/d is also −N mod ℓ. In fact y=(N+d)/ℓ and z=(N+N²/d)/ℓ. The ratios d/N are exactly the products of the prime factor occurrences using signs −1,0,+1; repeated primes give every integral signed exponent allowed by the divisor. Thus the walk equivalence includes the return map to denominators, not just a necessary condition.

## Safe-prime threshold

Suppose ℓ=2r+1 with r an odd prime. A step with a=r completes immediately, and steps a=0 do not matter. Of the remaining occurrences let t count primitive-root factors (odd a), and m count nonidentity square factors (even a). If t=0 there is no completion. If t≥1 and t+2m≥r, there is always a completion.

To see this use the coordinates modulo 2 and modulo r. The target is parity one and residue zero. Use one primitive step with either sign; this yields two points in the odd fiber. Pair the remaining primitive steps, discarding at most one. In each pair, taking both or neither gives an even fiber containing some {0,c,−c} with c≠0 modulo r: at least one of their sum and difference is nonzero. Each nonidentity square step gives another such triple. Adding this triple to a nonempty set on the r-cycle expands it by at least two until full. Indeed order the vertices by moving in increments c (which visits every vertex because r is prime). In each missing interval abutting the set both ends are added; when all missing intervals are singletons they are all added. Hence the odd fiber reaches size at least min(r,2+2⌊(t−1)/2⌋+2m), which is r under the stated hypothesis.

The threshold is sharp if only the two counts are retained. Take all primitive steps to be 1 and square steps to be 2; these step types are realized by primes in the classes g and g² by Dirichlet's theorem, and can be repeated. If t+2m<r no signed sum reaches r modulo 2r. The argument is therefore a graph criterion for this restricted arithmetic problem, not a claim that factor counts alone always decide larger safe-prime residuals.

When ℓ=7, all the allowed nontrivial steps are ±1 or ±2, so this criterion is exact, including the immediate −1 rule. For p=73 the choice x=19 leaves 3/(73·19), and both factors are 1 mod 3, so it fails. Choosing x=20 leaves 7/1460: the ratio 5/2 is −1 mod 7, giving y=292, z=730. For p prime with p≡−ℓ mod 4 and p≠ℓ, the choice x=(p+ℓ)/4 automatically has reduced residual ℓ/(px), so the threshold applies whenever the factor counts permit it.

## Replay

The following enumerates signed step multisets of lengths at most seven for ℓ=7,11,23. It checks 19,814 cases, including 6,316 with the sufficient threshold and 836 with no primitive step; the antipode step is immediate and is excluded.

```js
function verify(r){
 const Q=2*r, types=Array.from({length:r-1},(_,i)=>i+1);
 let checks=0,underHyp=0,noPrimitive=0;
 function go(start,left,bits,t,m){
  ++checks;
  const wins=!!(bits&(1<<r));
  const guarantee=t>0&&t+2*m>=r;
  if(guarantee){++underHyp;if(!wins)throw Error('false guarantee');}
  if(t===0){++noPrimitive;if(wins)throw Error('false obstruction');}
  if(r===3&&wins!==guarantee)throw Error('criterion at 7');
  if(!left)return;
  for(let i=start;i<types.length;i++){
   const a=types[i];let next=bits;
   for(let j=0;j<Q;j++)if(bits&(1<<j))
    next|=(1<<((j+a)%Q))|(1<<((j+Q-a)%Q));
   go(i,left-1,next,t+(a&1),m+1-(a&1));
  }
 }
 go(0,7,1,0,0);
 return [checks,underHyp,noPrimitive];
}
console.log([3,5,11].map(verify));
```
