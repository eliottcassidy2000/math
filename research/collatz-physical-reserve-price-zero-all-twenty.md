# A price-zero replacement closes the physical reserve triangle

The [eighteen-table reserve](https://github.com/eliottcassidy2000/math/blob/2922b9329cbea286bdeed58af6d5a3aa1f23ba52/research/collatz-physical-reserve-triangle-eighteen-tables.md) used phases 3776, 2944 and 1472. Keep 2944 and 1472; replace **3776 by 1516**. The new quotient word is the XOR of the two retained words in all twenty states, not just eighteen. The ordered pair of retained bits has counts (5,3,5,7) in lexicographic order. This changes one query while preserving both other reads and the original fourteen-query bank.

At T=1373, put v=6144T+1=8435713 and R=2124v−895=17917453517. The new product is 1516vR/4=(379v)R, with factors 3197135227 and 17917453517; the latter is exactly the permitted radius. It is distinct from the fourteen base products and the two retained reserve products because their phases are distinct from 1516. The phase has price zero: none of the ten strip divisors divides 1516. Thus this does not contradict the obstruction restricting all three reads to price three. This supplies the physical reserve, not a claim that the fourteen base reads alone correct two errors.

A separate repair leaves all three original products in place: the XOR of fresh phases 704 and 708 is precisely the defect on rows 8 and 19. Both are physical by the same factorization, but take two reads rather than the single swap above.

```js
const a=[164,184,84,124,94,144,104,129,59,64];
const v=6144n*1373n+1n,R=2124n*v-895n,N=v*R;
const mod=(x,p)=>(x%p+p)%p;
const m=a.map(c=>(BigInt(c)*N-mod(BigInt(c)*1229n-4n*1227n,6144n))/4n);
m.push(...m.map(x=>x+12n));
const W=y=>m.reduce((w,d,h)=>w|Number(BigInt(y)*N/4n/d&1n)<<h,0);
const base=[3612,4032,5704,6016,6136,6192,7176,7224,7316,7488,7544,7708];
const seen=[0,0,0,0];
for(let h=0;h<20;h++)seen[2*((W(2944)>>h)&1)+((W(1472)>>h)&1)]++;
if((W(2944)^W(1472))!==W(1516)||seen.join()!=='5,3,5,7')throw Error('triangle');
for(const y of [1516,704,708])if(y%4||BigInt(y/4)*v>R||base.includes(y))throw Error('fresh product');
if(a.some(d=>1516%d===0))throw Error('price');
if((W(3776)^W(2944)^W(1472))!==((1<<8)|(1<<19))||
   (W(704)^W(708))!==((1<<8)|(1<<19)))throw Error('old defect');
```
