# Adjacent OEO words: identical 5-adic disks, 1/28 overlap at 7

In the [length-53 square-source exclusion](https://github.com/eliottcassidy2000/math/blob/43d6a780f8dc3e0e1bafc4da92cd0e8fcd390210/research/collatz-first-thirteen-square-source-through-53-local-global-length-52.md), the two length-13 forward continuations have the same step-five landing and the same two candidate reverse tapes there. They do not create different 5-adic conditions. Write q for the raw step-five chord root and R_L for the would-be square endpoint of length L as a polynomial in q². The length-53 word inserts one O just before the final OEO, so
[
R_{53}=(6R_{52}-5)/9 .
]
This is an equality of affine maps, not a claim that both reverse histories are valid on the same integer.

At 5, R52 at q=0,1,2 is respectively 1,4,3 mod 5; R53 is 4,1,2. None is zero and the ratios of corresponding units are square. On **each** fixed preterminal word and on either forward continuation, the full allowed disk union is q=0,+1,−1 mod 5. The 5-adic Haar mass is 3/5 both separately and jointly. Reading further 5-adic digits cannot distinguish the two local square predicates.

At 7, the common first-digit passes are q=±1,±3. On ±1 the length-52 endpoint has a simple zero and the length-53 endpoint is a square unit; on ±3 the roles reverse. Within any of the four simple-zero disks, the vanishing endpoint is Haar uniform on 7Z_7, where the conditional fraction of squares is sum_(m≥1) (7−1)/(2·7^(2m))=1/16. Thus the exact common mass over q∈Z_7 is **1/28**. Separately the masses are 17/56 and 25/56 (two unit-square disks and three, respectively, plus two simple-zero disks apiece).

At 41 each tape can pass its square read mod 41 in isolation, but the length-53 tape forces q=0 mod 41 and length 52 rejects that class. The individual length-53 veto requires 41², as in the original proof. The original integral exclusions stand. All computations here use a common q-address in each p-adic projection; they neither identify the different ternary legality phases nor imply a joint integral witness.

```js
const coeff=[
 [2n**52n,113n*3n**30n,34169356509521263n],
 [2n**53n,113n*3n**31n,107114876230201421n]
];
if(coeff[1][0]*9n*coeff[0][1]!==6n*coeff[0][0]*coeff[1][1]||
   -9n*coeff[1][2]*coeff[0][1]!==(-6n*coeff[0][2]-5n*coeff[0][1])*coeff[1][1])throw Error('affine relation');
const mod=(x,p)=>(x%p+p)%p;
function tab(p){
 const t=Array.from({length:Number(p)},(_,i)=>BigInt(i));
 const sq=new Set(t.map(q=>q*q%p));
 return coeff.map(([K,M,N])=>t.map(q=>mod((K*q*q-N)*t.find(i=>M*i%p===1n),p)).map(v=>v===0n?0:sq.has(v)?1:-1));
}
const five=tab(5n),seven=tab(7n),big=tab(41n);
if(five.some(x=>x.join()!=='1,1,-1,-1,1'))throw Error('5 disks');
if(seven[0].join()!=='-1,0,-1,1,1,-1,0'||seven[1].join()!=='1,1,-1,0,0,-1,1')throw Error('7 disk types');
if(big[1][0]!==0||big[1].slice(1).some(x=>x!==-1)||big[0][0]!==-1)throw Error('41 disjoint');
```
