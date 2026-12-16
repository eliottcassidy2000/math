# The modulo 5 wall after the certified six-gap packets

Following the [certified consecutive witnesses](https://github.com/eliottcassidy2000/math/blob/3186061978b6d6b449f72646f12fc4efae0458fa/research/ramanujan-gilbreath-all-six-gap-sharp-cover.md), consider continuing the half-gap word
```
a, a+2, a+7, a+8, a, a+18, a, a .
```
The full admissibility test for its first six, seven and eight gaps is already a wheel on **a modulo 15**:

| Prefix length | Admissible shifts mod 15 |
|---:|---|
| 6 | 0, 3, 6, 12 |
| 7 | 0, 6, 12 |
| 8 | 0, 12 |

Thus the shift **a=3 stops at six unconditionally** for starts above 5. The seventh gap introduces the last missing residue mod 5. The shift **a=6 may take a seventh gap, but cannot take an eighth**: the eighth introduces the last missing residue instead. This is a statement about the marked prefix, not a limit on general Gilbreath arrays. The half-offset residue lists for these two exclusions are respectively `[0,3,3,3,4,2,3,1]` and `[0,1,4,2,1,2,1,2,3]` mod 5; multiplication by 2 and translating do not affect full residue coverage.

## From local screening to complete covers

Write H_i for the partial sums of the displayed half-gaps, so the endpoints are x+2H_i. There are at most nine endpoints. The even prime is handled by taking x odd, and primes ≥11 cannot be blocked by nine endpoints. At prime 3 the first six gaps already force 3|a. Modulo 5 gives the table. At 7 the occupied-residue counts for a=0,…,6 are `3,5,6,4,5,4,4`, the same at all three prefix lengths. This proves the entire admissibility classification.

Every admissible shift in the table also admits a CRT cover for **all interior positions in all the prescribed gaps**: use one distinct prime strictly larger than the total endpoint span and larger than 7 for each even interior offset, and choose its start residue to hit that offset. No such prime hits an endpoint. Separately choose nonblocking start residues for 2,3,5,7. In the resulting progression all the interior positions are composite once the start is large enough. The endpoint linear forms on the progression remain admissible: primes dividing the modulus do not hit a marked endpoint, and at every other prime (>7) there are too few forms to block. Dickson's conjecture would therefore realize every admissible shift as an actual consecutive prime packet. This implication is conditional; the modular exclusion and the cover are unconditional.

For **a=6**, one explicit cover of all seven gaps uses only primes up to **61** (no minimality claim). The actual offsets are `0,12,28,54,82,94,142,154`, and the progression starts at
```
x = 91440799865280294882379 (mod 117288381359406970983270).
```
This forces every intervening position composite, not the endpoints prime. In particular the next possible obstruction after the known six-gap witness is not the finite prime wheel.

## Replay

```js
const offsets=[0,2,7,8,0,18,0,0];
function half(a,k){const h=[0];for(const b of offsets.slice(0,k))h.push(h.at(-1)+a+b);return h;}
const allowed=[[0,3,6,12],[0,6,12],[0,12]];
for(let k=6;k<=8;k++){
 const good=[];
 for(let a=0;a<105;a++){
   const H=half(a,k);
   if([3,5,7].every(p=>new Set(H.map(x=>x%p)).size<p))good.push(a);
 }
 if(good.join()!==Array.from({length:105},(_,i)=>i).filter(a=>allowed[k-6].includes(a%15)).join())throw Error('admissibility');
}
const H=half(6,7), rules=[[3,1],[5,3],[7,2],[11,4],[13,11],[17,5],[19,17],[23,12],[29,11],[31,29],[37,20],[41,21],[43,32],[47,42],[53,1],[59,45],[61,5]];
let x=1n,M=2n;
for(const [p,r] of rules){
 if(p<3||Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0)||H.some(h=>h%p===r))throw Error('marked or nonprime divisor');
 const q=BigInt(p);
 if(M%q===0n)throw Error('duplicate divisor');
 while((x+2n*BigInt(r))%q!==0n)x+=M;
 M*=q;
}
for(let t=0;t<=2*H.at(-1);t++){
 const y=x+BigInt(t);if(t%2===0&&H.includes(t/2)){if(rules.some(([p])=>y%BigInt(p)===0n))throw Error('endpoint');}
 else if(t%2===0&&!rules.some(([p])=>y%BigInt(p)===0n))throw Error('hole');
}
if(x!==91440799865280294882379n||M!==117288381359406970983270n)throw Error('CRT');

```
