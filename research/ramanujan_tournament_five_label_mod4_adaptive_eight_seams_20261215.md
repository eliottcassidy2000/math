# Eight adaptive mod-four seam reads are necessary and sufficient on five labels

For a noiseless five-label labeled tournament, preserving the entire mod-four signless seam report takes exactly **eight adaptive reads**, compared with [nine fixed reads](https://github.com/eliottcassidy2000/math/commit/a9100f0675aa7b7742fcbe5b1ba5ee3334df788f). This is the mod-four stage only; resolving a residual cut/converse pair by its exact integer seam sum remains separate.

**Exact recursion.** Compress the 1,024 tournaments to the 1,008 full report words. A live set of reports is winning in depth d if it contains at most one word, or there is a seam whose four answer classes are all winning in depth d−1. This is necessary and sufficient by the first-query choice and the adversary's outcome. A constant query never helps; hence no optimal transcript repeats a query. Reject sets larger than 4^d as an exact counting rule. The replay rejects depths 5, 6, and 7, and accepts depth 8. Below 5 is also excluded by 1,008>4^4. Reading the successful choices gives an executable decision policy.

The fixed bound is also independently verified by direct masked-report counting in [this replay](https://github.com/eliottcassidy2000/math/commit/088263ac68730e5c5253912a27af856c6584b5f8): the maximum distinct report count at width eight is 992. Adaptivity here reduces the first stage, not just the later choice of which converse mark to re-read. This is a finite decision theorem, not a general-n claim.

```js
const n=5,edges=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
const masks=[];
for(let i=0;i<edges.length;i++)for(let j=i+1;j<edges.length;j++){
 const [a,b]=edges[i],[c,d]=edges[j];if(a===c||a===d||b===c||b===d)continue;
 masks.push([a,b].flatMap(x=>[c,d].map(y=>edges.findIndex(([v,w])=>v===Math.min(x,y)&&w===Math.max(x,y)))));
}
const full=Array.from({length:1024},(_,x)=>masks.reduce((v,S,j)=>v|((S.reduce((a,i)=>a+(x>>i&1),0)&3)<<(2*j)),0));

const V=[...new Set(full)],cache=new Map();let calls=0;
function win(A,d){
 calls++;if(A.length<=1)return true;if(!d||A.length>4**d)return false;
 const key=d+":"+A.join(",");if(cache.has(key))return cache.get(key);
 for(let j=0;j<15;j++){
  let B=[[],[],[],[]];for(let x of A)B[(x>>>(2*j))&3].push(x);
  if(B.some(C=>C.length===A.length))continue;
  B.sort((a,b)=>b.length-a.length);
  if(B.every(C=>win(C,d-1))){cache.set(key,true);return true;}
 }
 cache.set(key,false);return false;
}
for(let d=5;d<=9;d++){calls=0;let ok=win(V,d);console.log({d,ok,calls,states:cache.size});if(ok){if(d!==8)throw Error('unexpected optimum');break;}}

```
