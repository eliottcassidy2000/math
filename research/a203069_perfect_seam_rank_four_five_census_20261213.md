# A203069 perfect-seam census: ranks four and five through 2²⁰

The [rank-three bandwidth census](https://github.com/eliottcassidy2000/math/commit/3322f12663e1aef87d9718dd92328fe20be419a2) finds the first sub-quarter reach at 524,288 rows. A continuation using affine slices independently obtains [Cauchy's three rank-four kernels at 16,384](https://github.com/eliottcassidy2000/math/commit/20b9483509f7f8b5885380e2a4ac7c7ecc29739e) and gives all perfect rank-four counts and minimum reaches through 2²⁰. **No perfect rank-five kernel exists at any width through 2²⁰.** This is finite coverage, not a claim that rank five is impossible.

| q | rank-four kernels | minimum natural reach | minimum A203069 reach |
|---:|---:|---:|---:|
| 8,192 | 0 | — | — |
| 16,384 | 3 | 16,363 | 16,365 |
| 32,768 | 6 | 32,639 | 32,639 |
| 65,536 | 21 | 57,215 | 57,215 |
| 131,072 | 38 | 126,463 | 126,465 |
| 262,144 | 276 | 228,607 | 228,611 |
| 524,288 | 584 | 392,895 | 392,897 |
| 1,048,576 | 1,172 | 785,391 | 785,391 |

Each nonempty line has unique natural and positional minimizers. The composite test is only for opposite-parity repaired pairs; the bandwidth includes all nonzero kernel differences and is not a claim about actual successor edges.

## Affine lifting and canonical parent

At rank r, the odd directions in a perfect kernel form an affine (r−1)-flat in the set of good odd differences. Conversely such a flat F gives the kernel: its even part is the direction (F-F). Group all good affine flats of a given dimension by that direction. Two distinct flats of the same direction are disjoint and their union is the next-dimensional flat. This enumerates every next-dimensional flat; to remove duplicates keep only the parent direction with the largest bit of the new direction forced to zero. The hyperplane is canonical because the first half of the new direction's labels in numerical order are exactly those with that bit zero. In the code the sorted list of the parent's nonzero vectors must match that initial segment.

For the bandwidth evaluation, the row-to-restricted-position displacement D is measured from the exact greedy replay. A natural-reach optimum limits the positional candidate list to natural reach at most that optimum plus 4D, as proved in the rank-three replay. All XOR possibilities are screened, not just the ones that attain this band. For absence at smaller widths one must run them separately, because good odd differences can disappear under increasing width; the code therefore checks each listed width. Widths below 8,192 have no rank-four kernel by Cauchy's exhaustive certificate, so they cannot have rank five.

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
 let nat=q,pk=[],np=0,count=0,planes=new Map();
 for(let i=0;i<good.length;i++)for(let j=i+1;j<good.length;j++)for(let k=j+1;k<good.length;k++){
  const a=good[i],b=good[j],c=good[k],d=a^b^c;
  if(d<=c||!g.has(d))continue;count++;
  const S=[a,b,c,d,a^b,a^c,b^c], m=Math.max(...S);
  const key=S.slice(4).sort((u,v)=>u-v).join(',');let row=planes.get(key);if(!row)planes.set(key,row=[]);row.push([a,b,c,d]);
  if(m<nat){nat=m;np=0;}if(m===nat)np++;
  if(m<=nat+4*D)pk.push([m,S]);
 }
 const cache=new Map();function span(d){if(cache.has(d))return cache.get(d);let s=0;for(let i=0;i<q;i++)s=Math.max(s,Math.abs(pos[i]-pos[i^d]));cache.set(d,s);return s;}
 let bw=q,sol=[];
 for(const [m,S] of pk)if(m<=nat+4*D){
  const w=Math.max(...S.map(span));if(w<bw){bw=w;sol=[];}if(w===bw)sol.push(S);
 }
 function refine(groups,dim){
  let next=new Map(),counts=0,nat=q, cases=[];
  for(const [key,rows] of groups){
   const dir=key.split(',').map(Number);if(rows.length<2)continue;
   for(let i=0;i<rows.length;i++)for(let j=i+1;j<rows.length;j++){
    const a=rows[i],b=rows[j],merge=a.concat(b).sort((u,v)=>u-v),root=merge[0];
    const ds=merge.slice(1).map(x=>x^root).sort((u,v)=>u-v);
    // Keep the unique parent direction with lexicographically smallest sorted nonzero list.
    if(dir.some((v,k)=>v!==ds[k]))continue;
    counts++;
    const dkey=ds.join(',');let list=next.get(dkey);if(!list)next.set(dkey,list=[]);list.push(merge);
    const S=merge.concat(ds), m=Math.max(...S);
    if(m<nat)nat=m;
    if(m<=nat+4*D)cases.push([m,S]);
   }
  }
  let bw=q,sol=0,nsol=0;
  for(const [m,ds] of cases)if(m<=nat+4*D){
   if(m===nat)nsol++;
   const z=Math.max(...ds.map(span));if(z<bw){bw=z;sol=0}if(z===bw)sol++;
  }
  return {next,counts,nat,bw,sol,nsol};
 }
 const rs=[];
 for(let dim=3,cur=planes;dim<=5;dim++){
  const t=refine(cur,dim);rs.push({dim,...Object.fromEntries(Object.entries(t).filter(([k])=>k!=='next'))});cur=t.next;
 }
 return {q,count,rs};

}
const data=[8192,16384,32768,65536,131072,262144,524288,1048576].map(run);
if(data.map(x=>x.rs[0].counts).join()!=="0,3,6,21,38,276,584,1172"||
    data.slice(1).map(x=>x.rs[0].bw).join()!=="16365,32639,57215,126465,228611,392897,785391"||
    data.some(x=>x.rs[1].counts||x.rs[2].counts))throw Error("rank extension");
console.log(JSON.stringify(data));
```
