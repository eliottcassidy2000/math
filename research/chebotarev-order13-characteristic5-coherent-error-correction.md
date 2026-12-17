# Seven marked slots correct one error at order 13 in characteristic 5

The [quartet-clean optimum](https://github.com/eliottcassidy2000/math/blob/5a00435d69eec7c9ca545b12c1549e3cc69e8cb6/research/chebotarev-marked-orbit-sharp-fault-capacity-through-23.md) has five slots, so using only clean banks cannot correct a single arbitrary erroneous reading. Retain the actual competing inverse classes and the relative projective chart instead of merging all bad quartets. Then the sharp budgets for one, two and three errors are **7, 10, 12** readings. For one error, 728 seven-slot banks work; for example choose times 0,1,2,3,4,5,7. This result assumes the time marks are supplied and mistakes are in whole point values.

For each pair of inverse classes and each triple of times, uniquely match the two ordered triples by a projectivity. Keep the entire equalizer of that projectivity and that pair (not just the colliding quartets). These are all agreement sets of size at least three, since three agrees determine the matching projectivity. Their distinct sizes are 3,4,5 with respectively 286,117,39 sets. For any fixed bank, its distance between inverse classes is its size minus the largest intersection with one equalizer. Optimize that distance at each size and use the exact unique-error condition distance ≥2t+1. The resulting table is:

| Slots | Best distance | Banks at best distance |
|---:|---:|---:|
| 5 | 2 | 78 |
| 6 | 2 | 1404 |
| 7 | 3 | 728 |
| 8 | 4 | 39 |
| 9 | 4 | 715 |
| 10 | 5 | 286 |
| 11 | 6 | 78 |
| 12 | 7 | 13 |
| 13 | 8 | 1 |

Every three distinct points can be matched exactly, ruling out all remaining smaller budgets. The lower bounds apply to fixed banks and all projective charts. These computed distances do not decide adaptive slot selection. This extends [gluing atlas B02](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): multiple fourth-point collision reports need a common witness to enlarge the problematic fiber.

## Exact independent replay

Work over F₅[X]/(X⁴−3). The polynomial is irreducible: X⁴=3 would require any root to have multiplicative order 16, since 3 has order 4; 16 divides neither 5−1 nor 25−1, so no factor of degree one or two exists. This field contains order-13 roots, and all six inverse classes are represented by the powers 1 through 6 of any primitive root. Matching calculations over this finite field also suffice over the algebraic closure, since the projectivity determined by two triples of field-valued points is itself defined over the field.

```js
function mul(a,b){const c=Array(7).fill(0);for(let i=0;i<4;i++){let u=a%5;a=Math.floor(a/5);let z=b;for(let j=0;j<4;j++){c[i+j]+=u*(z%5);z=Math.floor(z/5);}}for(let i=6;i>=4;i--)c[i-4]+=3*c[i];return c.slice(0,4).reduce((v,x,i)=>v+(x%5)*5**i,0);}
function sub(a,b){let z=0;for(let i=0;i<4;i++){z+=((a%5-b%5+5)%5)*5**i;a=Math.floor(a/5);b=Math.floor(b/5);}return z;}
function pow(a,n){let z=1;while(n){if(n%2)z=mul(z,a);a=mul(a,a);n>>=1;}return z;}
const q=Array.from({length:623},(_,i)=>2+i).find(x=>pow(x,13)===1);
const W=Array.from({length:6},(_,i)=>Array.from({length:13},(_,j)=>pow(q,(i+1)*j%13)));
const F=new Set();
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)
 for(let a=0;a<11;a++)for(let b=a+1;b<12;b++)for(let c=b+1;c<13;c++){
  function frac(w,t){return [mul(sub(w[a],w[c]),sub(w[b],w[t])),mul(sub(w[a],w[t]),sub(w[b],w[c]))];}
  let mask=(1<<a)|(1<<b)|(1<<c);
  for(let t=0;t<13;t++)if(t!==a&&t!==b&&t!==c){const [u,v]=frac(W[i],t),[x,y]=frac(W[j],t);if(mul(u,y)===mul(v,x))mask|=1<<t;}
  F.add(mask);
 }
const pop = Array.from({length:8192},(_,n)=>n.toString(2).replace(/0/g,"").length);
const histogram={};for(const g of F)histogram[pop[g]]=(histogram[pop[g]]||0)+1;
let table=Array.from({length:14},()=>[0,0,0]);for(let s=0;s<8192;s++){const k=pop[s];if(k<3)continue;let a=0;for(const g of F)a=Math.max(a,pop[s&g]);const d=k-a,t=table[k];if(d>t[0]){t[0]=d;t[1]=0;t[2]=s;}if(d===t[0])t[1]++;}
if(q!==157||JSON.stringify(histogram)!=='{"3":286,"4":117,"5":39}'||
 JSON.stringify(table.slice(7).map(t=>t.slice(0,2)))!=='[[3,728],[4,39],[4,715],[5,286],[6,78],[7,13],[8,1]]')throw Error("census");
```
