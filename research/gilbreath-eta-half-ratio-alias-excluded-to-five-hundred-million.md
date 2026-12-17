# The alternating half-ratio eta alias does not occur below 500 million

This checks the specific ratio in the [admissible five-probe alias family](https://github.com/eliottcassidy2000/math/blob/515741d6160f373b466c33f6fdc0aa05ae45fd94/research/gilbreath-eta-first-row-one-erasure-one-lie-and-alternating-alias.md), not all ratios. No two consecutive six-prime blocks contained below 500,000,000 agree at alternating eta gaps 1,3,5 with ordinary sampled gap ratio 1/2 (or, after interchanging blocks, 2).

If p<q are a sampled pair in the smaller-scale block and g=q−p is the larger ordinary gap, the corresponding eta-product identity forces the other pair to have sum 2(p+q) and difference g/2. Thus its ordered endpoints are p+q±g/4. This needs 4|g. Once the smaller-scale block is named, all six candidate endpoints are forced. The safe cutoff is on the **first** start, not the last:  the first transformed endpoint is 2p+3g/4>2p. The replay below scans through N/2 plus the successor primes needed to complete the last starts. It then checks every intervening odd address for consecutivity. For starts below N/2 with the whole small block already there, eleven candidates survive endpoint primality, and none passes consecutivity.

```js
function scan(N){
const mark=new Uint8Array((N>>1)+1);
for(let p=3;p*p<=N;p+=2)if(!mark[p>>1])for(let k=p*p;k<=N;k+=2*p)mark[k>>1]=1;
const prime=x=>x>=3&&x<=N&&x%2===1&&!mark[x>>1];
const hits=[], a=[];let eligible=0;
for(let p=5;p<=N;p+=2)if(prime(p)){
 a.push(p);if(a.length!==6)continue;if(a[0]>=N/2)break;
 const b=[];let ok=true;
 for(let j=0;j<6;j+=2){
  const g=a[j+1]-a[j];
  if(g%4){ok=false;break;}
  const q=a[j]+a[j+1],h=g/4;
  if(!prime(q-h)||!prime(q+h)){ok=false;break;}
  b.push(q-h,q+h);
 }
 if(ok){eligible++;for(let i=0;i<5&&ok;i++)for(let j=b[i]+2;j<b[i+1];j+=2)if(prime(j)){ok=false;break;}
 if(ok){hits.push([a.slice(),b]);break}}
 a.shift();
}
return {N,eligible,hits};}
const z=scan(500000000);
if(z.hits.length)throw Error(JSON.stringify(z));
console.log(z);
```
This is a finite exclusion, not evidence that the conditional family is inadmissible.
