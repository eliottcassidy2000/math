# Cap-two certificates through 8,388,608 genuine prime half-gaps

This extends the [first-nonzero cap-two replay](https://github.com/eliottcassidy2000/abstract-structures/blob/85af5143eeb0ac969faeb7dcbcdf0d569fa83c76/abstract-concepts/gilbreath-ternary-first-nonzero-wall-certificate.md) and independently confirms [the 2,097,152-gap result](https://github.com/eliottcassidy2000/abstract-structures/blob/4096338b19989e8982a2fb74fdc3aaf75c28f53e/abstract-concepts/gilbreath-cap-three-odd-ancestry-and-period-four-wall-language.md). The rows start with consecutive odd-prime half-gaps from 3. Offsets below are zero-based.

| Half-gaps | Last prime | First cap-two depth | First nonzero offset and value | First binary depth |
|---:|---:|---:|---|---:|
| 2,097,152 | 34,136,077 | 160 | 5,1 | 161 |
| 4,194,304 | 71,378,621 | 160 | 5,1 | 161 |
| 8,388,608 | 148,948,157 | 171 | 0,1 | 174 |

The shallow left wall is checked at every depth up to the final binary row. The cap-two criterion alone certifies the largest prefix from depth 171 onward, including its nonbinary entries.

## The exact coverage frontier

For a depth d, let j be the index of the first entry >2 in the row of the largest prefix, or the full row length if no such entry remains. Then d+j is the largest number of initial half-gaps whose row at depth d is capped, with empty rows excluded. This follows because every smaller triangular prefix agrees at every common position. The frontier is nondecreasing: differencing a capped section preserves the cap. There are 67 strict advances before the full prefix is covered. For example it reaches 1,319,947 at depth 158 and then 5,418,136 at depth 160, so the repeated dyadic depth is a real plateau in the first-cap time. Every recorded capped section has first nonzero 1 (or no nonzero), hence certifies each smaller section it newly covers.

This is a finite audit, not evidence that the cap time eventually stops growing. The [guarded superincreasing-prime theorem](https://github.com/eliottcassidy2000/math/blob/e38acf67c534ccf095365620f252faff9911f675/research/weil-gilbreath-fixed-depth-unbounded-increasing-prime-runs.md) rules out any uniform fixed cap at any fixed depth. What remains is a moving cap with safe left boundary on arbitrarily long prefixes, or a different wall mechanism.

```js
const N=1<<23,L=165000000, C=new Uint8Array(L>>1);
for(let p=3;p*p<L;p+=2)if(!C[p>>1])for(let j=(p*p)>>1;j<C.length;j+=p)C[j]=1;
const a=new Uint16Array(N);const ends=[],endsAt=new Set(Array.from({length:17},(_,j)=>1<<(j+7)));
let prev=3,k=0;for(let p=5;p<L&&k<N;p+=2)if(!C[p>>1]){a[k++]=(p-prev)/2;prev=p;if(endsAt.has(k))ends.push([k,p]);}
if(k!==N)throw Error([k,prev]);
const dyad=ends.map(x=>[...x,null,null]),front=[];let before=0,n=N;
for(let d=0;d<N;d++){
 if(a[0]>1)throw Error("wall "+d);
 let f=0;while(f<n&&a[f]<=2)f++;
 let j=0;while(j<f&&a[j]===0)j++;
 let g=0;while(g<n&&a[g]<=1)g++;
 const cov=f+d;if(cov<before)throw Error("non-monotone");
 if(cov>before){front.push([d,cov,j<f?j:-1,j<f?a[j]:0,f<n?a[f]:null]);before=cov;}
 for(let u of dyad){if(u[2]===null&&cov>=u[0])u[2]=[d,j<u[0]-d?j:-1,j<u[0]-d?a[j]:0];if(u[3]===null&&g+d>=u[0])u[3]=d;}
 if(f===n&&g===n)break;
 for(let i=0;i<n-1;i++){let x=a[i]-a[i+1];a[i]=Math.abs(x);}
 n--;
}

if(JSON.stringify(dyad.slice(-3))!==JSON.stringify([[2097152,34136077,[160,5,1],161],[4194304,71378621,[160,5,1],161],[8388608,148948157,[171,0,1],174]]))throw Error("dyadic replay");
if(front.length!==67||front.some(x=>x[3]===2)||!front.some(x=>x[0]===160&&x[1]===5418136))throw Error("frontier replay");
```
