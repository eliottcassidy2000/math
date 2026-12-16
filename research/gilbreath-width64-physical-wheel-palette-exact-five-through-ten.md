# Width-64 same-gap prime wheels: exact heights through ten marked alternatives

Use the [three- and four-letter model](https://github.com/eliottcassidy2000/math/blob/d41010190de80963cc8d448a30cf06d632f05c2b/research/littlewood-gilbreath-width64-physical-three-four-letter-height.md): eight repeats of an eight-gap period, a common marked position, and identical positive physical gaps on every prime wheel. Each alternative can have its own allowed starting residue on each wheel. The exact least possible largest gap is:

| Number of marks | Largest gap | Forced filler |
| ---: | ---: | ---: |
| 4 | 570,570 | 570,570 |
| 5 | 1,140,300 | 570,570 |
| 6 | 1,257,480 | 570,570 |
| 7 | 1,667,400 | 570,570 |
| 8 | 1,754,340 | 570,570 |
| 9 | 2,142,840 | 570,570 |
| 10 | 2,846,970 | 1,141,140 |

For five through nine, the first nine admissible marked gaps, in units of 210, are 1109, 1503, 2075, 2653, 5430, 5988, 7940, 8354, 10204. The first k suffice at the corresponding optimum. At ten the filler finally doubles. An optimal mark bank in the same units is 2218, 3006, 4150, 5306, 5743, 10015, 10860, 11001, 11976, 13557. The only optimal filler/offset pairs in the new rows use the stated forced filler with offset 2 or 5 (zero-based).

Between interior marked cells a full run of seven filler gaps occurs regardless of offset. For p=2,3,5,7 a nonzero filler would cover the wheel on that run. With filler zero mod p, eight occurrences of a nonzero mark likewise cover the residue field. Thus every gap is a multiple of 210. For primes greater than 65 a 65-address block cannot cover the wheel. The remaining wheels are exactly 11 through 61, and division by 210 preserves admissibility there.

For each normalized filler and mark below the exhibited height H=13,557, intersect the prime tables' 8-bit masks of valid offsets. The first two masks repeat with period 143, so skip all cells vanishing there. With filler and offset fixed, marks are scanned in increasing order: the best cap for k marks is max(filler,kth surviving mark). Every better solution would already lie in the scanned square. This reproduces the earlier two-, three-, and four-mark caps as a check. This is simultaneous wheel admissibility with independent starts; it neither imposes a shared seam nor proves that consecutive primes realize the gaps.

```js
const primes=[11,13,17,19,23,29,31,37,41,43,47,53,59,61]; const tables={}; for(const p of primes){const T=new Uint8Array(p*p);const seen=new Uint16Array(p);let stamp=0;for(let f=0;f<p;f++)for(let a=0;a<p;a++)for(let j=0;j<8;j++){stamp++;let z=0,ct=1;seen[0]=stamp;for(let i=0;i<64&&ct<p;i++){z=(z+(i%8===j?a:f))%p;if(seen[z]!==stamp){seen[z]=stamp;ct++;}}if(ct<p)T[f*p+a]|=1<<j;}tables[p]=T;}

function extend(H,K){
 let M=Array.from({length:K+1},()=>[Infinity,[]]);let visited=0;
 for(let f=1;f<=H;f++){
  let V=Array.from({length:8},()=>[]);
  let per=primes.map(p=>tables[p].subarray((f%p)*p,(f%p+1)*p));
  // Wheel profiles for 11 and 13 repeat every 143; only advance over surviving first two residues.
  let keep=[];
  for(let a=1;a<=143;a++){let u=per[0][a%11]&per[1][a%13];if(u)keep.push([a,u]);}
  for(let off=0;off<H;off+=143)for(let [res,mask0] of keep){
   let a=off+res;if(a>H)break;let mask=mask0;
   for(let j=2;j<primes.length;j++){mask&=per[j][a%primes[j]];if(!mask)break;}
   if(!mask)continue;
   visited++;
   for(let j=0;j<8;j++)if((mask>>j)&1&&V[j].length<K)V[j].push(a);
  }
  for(let j=0;j<8;j++)for(let k=2;k<=V[j].length;k++){let m=Math.max(f,V[j][k-1]);if(m<M[k][0])M[k]=[m,[]];if(m===M[k][0])M[k][1].push([f,j,V[j].slice(0,k)]);}
 }
 return {M,visited};
}
const T=extend(13557,10).M;
const wants=[1024,2717,2717,5430,5988,7940,8354,10204,13557];
for(let k=2;k<=10;k++)if(T[k][0]!==wants[k-2])throw Error("height "+k);
for(let k=5;k<=10;k++){
 const row=T[k][1],F=k===10?5434:2717;
 if(row.map(v=>[v[0],v[1]].join()).join(";")!==F+",2;"+F+",5")throw Error("filler and offset "+k);
}
```
