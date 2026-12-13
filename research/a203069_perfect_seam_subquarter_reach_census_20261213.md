# First sub-quarter A203069 perfect-seam reach, and a census through 2²⁰

For a labelled board of width q=2^n and a rank-three XOR kernel, a perfect seam has composite sums at *every opposite-parity repaired pair*. Positional bandwidth uses the order after deleting labels above q from the infinite A203069 permutation. Same-parity repaired pairs are still included in the bandwidth, even though the composite requirement only tests opposite parities. Continue [Littlewood's exact table through 8192](https://github.com/eliottcassidy2000/math/commit/d9809576d2cb3624184602b77f817bd2a3e3ec4f).

The first power-of-two width with a perfect rank-three seam of positional reach **less than q/4** is **524,288**. The exact reach there is **130,755**, with a unique minimizing kernel. At 1,048,576 there is again a unique minimizer, with reach **261,107**. The lower widths, including all possible widths below 512, are covered by the previous runs and the checks below. This does not change the unrestricted 64-row count of 224.

| q | perfect odd differences | perfect rank-three kernels | natural reach | positional reach |
|---:|---:|---:|---:|---:|
| 16,384 | 83 | 882 | 7,903 | 7,907 |
| 32,768 | 106 | 1,643 | 16,123 | 16,125 |
| 65,536 | 167 | 5,377 | 28,543 | 28,545 |
| 131,072 | 231 | 10,985 | 57,247 | 57,251 |
| 262,144 | 339 | 35,900 | 112,639 | 112,645 |
| 524,288 | 467 | 75,176 | 130,751 | 130,755 |
| 1,048,576 | 637 | 163,332 | 261,103 | 261,107 |

Every displayed natural and positional minimizer is unique. At the first sub-quarter width, the nonzero differences are the four odd ones 65023,65279,130495,130751 and the three even ones 768,65600,66368. At 2²⁰ the odd ones are 113663,131055,245759,261103 and the even ones are 17424,132096,147472.

## Why the fast scan is exact

For every odd difference d, look at sums d+2+2a across all submasks a of (q−1) XOR d. The sieve is initialized through 8q, enough for all these sums; it also covers all consecutive candidates actually tested by the greedy-order replay (the replay checks overflow). The odd nonzero coset of a parity-crossing rank-three kernel is a set of four distinct odd directions of zero XOR. Conversely such a set determines the rank-three kernel by taking its fourth point from the first three and adding their three even pair differences. Counting increasing triples and keeping the XOR only if it is larger than the other three counts each kernel once.

Use the exact restricted positions to measure maximum displacement D, rather than assuming a universal displacement theorem. For each kernel, positional and natural reaches differ by at most 2D. Therefore once a candidate natural reach n_0 is known, no kernel of natural reach greater than n_0+4D can attain the positional optimum: the candidate itself has positional reach at most n_0+2D. Updating n_0 during the search is safe because it only decreases. The replay queries positional reaches only for those final surviving candidates, caching each difference. It independently finds D=8 at all checked widths. The independent controls through 8192 reproduce all earlier exhaustive results, including the absence of perfect seams at widths 8 through 256.

For asymptotics, the [shifted-prime period estimate](https://github.com/eliottcassidy2000/math/commit/41712f00e9b5d2108163a2b071fb02e3989850a1) independently agrees with [Riemann's pooled-period bound](https://github.com/eliottcassidy2000/math/commit/e7c8690eeadeeebb5e6f7f2f1b3804e9f2342580). No such asymptotic estimate is needed to certify these finite reaches.

```js
function base(q) {
 const pr=new Uint8Array(8*q).fill(1);pr[0]=pr[1]=0;
 for(let i=2;i*i<pr.length;i++)if(pr[i])for(let j=i*i;j<pr.length;j+=i)pr[j]=0;
 const good=[];
 for(let d=1;d<q;d+=2){const f=(q-1)^d;let a=f;while(!pr[d+2+2*a]&&a)a=(a-1)&f;if(!pr[d+2+2*a])good.push(d);}
 return {pr,good};
} 
function run(q){
 const {pr,good}=base(q),g=new Set(good);
 const seen=new Uint8Array(3*q),pos=new Int32Array(q);
 let lo=[2,3],old=1,ct=1;seen[1]=1;
 while(ct<q){
  const side=1-(old&1);
  let v=lo[side];
  for(;;v+=2){if(v>=seen.length||v+old>=pr.length)throw Error("sieve overrun");if(!seen[v]&&!pr[v+old])break;}
  seen[v]=1;old=v;
  if(v===lo[side])while(seen[lo[side]])lo[side]+=2;
  if(v<=q)pos[v-1]=ct++;
 }
 let D=0;for(let i=0;i<q;i++)D=Math.max(D,Math.abs(pos[i]-i));
 let nat=q,pk=[],np=0,count=0;
 for(let i=0;i<good.length;i++)for(let j=i+1;j<good.length;j++)for(let k=j+1;k<good.length;k++){
  const a=good[i],b=good[j],c=good[k],d=a^b^c;
  if(d<=c||!g.has(d))continue;count++;
  const S=[a,b,c,d,a^b,a^c,b^c], m=Math.max(...S);
  if(m<nat){nat=m;np=0;}if(m===nat)np++;
  if(m<=nat+4*D)pk.push([m,S]);
 }
 const cache=new Map();function span(d){if(cache.has(d))return cache.get(d);let s=0;for(let i=0;i<q;i++)s=Math.max(s,Math.abs(pos[i]-pos[i^d]));cache.set(d,s);return s;}
 let bw=q,sol=[];
 for(const [m,S] of pk)if(m<=nat+4*D){
  const w=Math.max(...S.map(span));if(w<bw){bw=w;sol=[];}if(w===bw)sol.push(S);
 }
 return {q,g:good.length,count,nat,np,bw,posMin:sol.length,sol:sol.length===1?sol[0]:null,D};
}
const low=[8,16,32,64,128,256].map(run);
if(low.some(v=>v.count))throw Error("unexpected small perfect seam");
const old=[1024,2048,4096].map(run);
if(old.map(v=>v.bw).join()!=="895,1546,2049"||old.map(v=>v.count).join()!=="8,46,91")
  throw Error("early bandwidth controls");
const R=[512,8192,16384,32768,65536,131072,262144,524288,1048576].map(run);
if(R.map(x=>x.bw).join()!=="446,6009,7907,16125,28545,57251,112645,130755,261107"||
   R.map(x=>x.count).join()!=="7,331,882,1643,5377,10985,35900,75176,163332"||
   R.some(x=>x.posMin!==1||x.np!==1||x.D!==8))throw Error("census discrepancy");
for(const row of R)console.log(row);
```
