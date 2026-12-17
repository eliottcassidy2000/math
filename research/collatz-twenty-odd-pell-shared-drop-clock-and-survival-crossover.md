# A shared drop-time clock and a survival crossover on the twenty-odd Pell branches

The [two post-bridge exponent registers](https://github.com/eliottcassidy2000/math/blob/137f048a5b20fdeb4c637c9e5c8bd4923fdea8ae/research/collatz-twenty-odd-pell-exponent-exact-post-bridge-densities.md) give exact uniform binary suffixes, but the two conditional survival laws do **not** stochastically order one another. The three-halving branch starts dropping earlier (step 32 versus 34), yet by step 54 it has a larger survivor proportion. The difference comes from a finite mixture, not from any higher-precision exception in the register.

## Synchronize at absolute time 27

On the two-halving branch, one forced odd step after the bridge gives prefix (27 steps,21 odds), followed by a completely free suffix. On the three-halving branch the bridge ends at (25,20). Its next two bits are free, and all four possibilities survive through 27 because even the smallest slope, 3^20/2^27, exceeds one. At the same absolute time the odd counts are 20,21,22 with weights 1/4,1/2,1/4. Conditional on exactly one odd among those two bits, its entire first-drop law agrees with the two-halving law in the exponent-density limit.

Let S_K(n) be the exact count of free n-bit suffixes that keep every prefix slope above one, starting at (27,K). Then the difference, three-halving minus two-halving, at t=27+n is
`[S_20(n)+S_22(n)-2 S_21(n)] / 2^(n+2)`.
All branches refer to the same absolute time and seed threshold. The fixed cutoff probabilities agree through step 31. The difference is −1/128 at step 32 and 279949/2^29 at step 54. The recurrence below certifies it is negative for t=32,…,53 and positive for t=54,…,1027. No assertion of an eventual sign is made. At each fixed cutoff a finite set of small seeds can behave differently from its slope word; that set does not change the limiting proportions.

## One absolute Beatty mask

Write a=log₃(2). On the three-halving cylinder a first drop at absolute time t on arbitrarily large seeds is possible exactly when t≥32 and
`floor(a*t) > floor(a*(t−1))`.
On the two-halving cylinder the identical condition holds with t≥34. Indeed a first drop must end in an even step. The total odd count J at that point must lie strictly between a(t−1) and at, giving the mask. After the respective free launch (25,20) or (27,21), such a J is in range: J≥20 or 21 by the stated first time, and J−K ≤ t−T−1 because aT<K and a<1. Put the J−K odd steps first and the remaining steps even. The slope increases and then decreases, so the penultimate slope is above one and the last below it. The exact parity register realizes the word on infinitely many lifts. Before the first listed time even the smallest available slope stays above one, and the actual shortcut adds a nonnegative carry, so there is no earlier drop for positive seeds in either bridge cylinder.

Thus the set of drop **times** possible on arbitrarily large seeds is common to the two branches from step 34 onward, of density log₃(2). Its measure has nothing to do with the different relative densities of **seeds**. The [fair-word first-passage estimate](https://github.com/eliottcassidy2000/math/blob/0cea617eccde5bf233166d8c23073e64d4c08af9/research/ramanujan-collatz-marked-pell-first-drop-sharp-tail.md) applies to each fixed starting capital in the mixture, so both tails are of order 0.96590655^n/n^(3/2), not just an endpoint exponential bound. Neither the finite crossover nor the tail estimate rules out exceptional Pell indices or certifies descent for general Collatz seeds.

```js
const P=Array.from({length:1030},(_,i)=>3n**BigInt(i));
let V=Array.from({length:3},()=>[1n]),last=0,out=[];
for(let n=1;n<=1000;n++){
 const u=2n**BigInt(27+n);
 V=V.map((D,k)=>{const E=Array(D.length+1).fill(0n);
  for(let j=0;j<D.length;j++)for(let b=0;b<2;b++)
   if(D[j]&&P[20+k+j+b]>u)E[j+b]+=D[j];
  return E;});
 const [a,b,c]=V.map(A=>A.reduce((x,y)=>x+y,0n));
 const B=a+c-2n*b,sgn=B<0n?-1:B>0n?1:0;
 if(sgn!==last){out.push([n+27,sgn,String(B)]);last=sgn;}
}
if(JSON.stringify(out)!=='[[32,-1,"-1"],[54,1,"279949"]]')throw Error("crossings");
if(!(2n**31n<3n**20n&&3n**20n<2n**32n&&2n**33n<3n**21n&&3n**21n<2n**34n))throw Error("first opportunities");
```
