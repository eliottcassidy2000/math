# Which part of a physical histogram fault has to persist?

In the [prime-23 punctured pair observer](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4330e59e766a98bd6804cdc829b62f4fe8cd2cd1/sources/project11-prime23-punctured-histogram-sticky-and-refreshed-cell-fault.md), choose a displacement from 1 through 11 and read the unordered histogram of its 21 nonzero-to-nonzero site pairs. There are 506 possible moving charts. A query can overwrite one nonzero physical charge cell, or return the clean result. Compare two intermediate persistence models:

- **Fixed site:** there is one hidden physical site throughout; the replacing field value can vary on each read.
- **Fixed value:** there is one hidden replacing field value throughout; its physical site can vary on each read.

The minimum number of queries is the same in the two intermediate models, but not the allowed fixed banks:

| Target | Fixed site: fixed/adaptive | Fixed value: fixed/adaptive | Optimal fixed banks, respectively |
|:--|:--:|:--:|:--:|
| Whole chart | 3/2 | 3/2 | 165, 99 |
| Packet budget | 2/2 | 2/2 | 55, 44 |
| Spare flag | 1/1 | 1/1 | 11, 11 |

In the fixed-site model **every triple** of distinct displacements works for the chart. In the fixed-value model some triples fail, for example {1,3,5}, and {1,2,3} works. For packet budget every pair works with fixed site. Under fixed value a bank containing 1 fails exactly when its second displacement is 4 or 6.

For comparison, persisting both the site and its value costs only two fixed chart queries; persisting neither costs four. Thus either kind of persistence saves one fixed query, but they are not interchangeable at the level of a specific bank.

## Why the finite calculation is exact

A state is now (chart, persistent parameter). After normalizing the first displacement to 1 by field dilation, retain every state compatible with its reported histogram. A clean report must retain *all* persistent parameters for that chart; a report from an actual change retains just the recorded site or value. For each pair of states with different requested outputs, compute the displacement mask where their possible report sets intersect. Choices of the nonpersistent parameter are independent on every query, so a pair defeats an entire fixed bank exactly when its mask contains that bank. To test a second adaptive query, take the union of these bad masks **within the actual first-report fiber**, rather than across fibers. There are 398 ambiguous first fibers for the chart and 22 for the budget; the spare flag is already determined. The fixed-site second-query availability histogram for the chart is 76 fibers with nine good choices and 322 with ten; the fixed-value counts are 18, 26, 106, 248 fibers with seven, eight, nine, ten choices respectively. Thus adaptation always succeeds in two. One fails on the nonempty ambiguous fibers, and rotating a bank to contain 1 is valid because dilation transports even a fixed replacement value by a single common factor.

The normalized anchored optimum counts are 45 and 27 for three-query chart banks, 10 and 8 for two-query budget banks. If a bank has k displacements, its global count is 11/k times the count among banks containing 1, by dilation transitivity and double counting incidences. This is a finite observer result, not terminal Witt reconstruction.

## Replay

The first fibers below are exactly as in the sticky/refreshed audit. The extension retains one coordinate and varies the other independently.

```js
const p=23, V=Array.from({length:p},(_,i)=>i), U=V.slice(1), M=x=>(x%p+p)%p;
const inv=[0,...U.map(x=>U.find(y=>x*y%p===1))];
const H=[2,11,20,21,22], pop=x=>x===0?5:x===8?2:H.includes(x)?0:1;
const ell=V.map(x=>{let z=1,v=0;for(const j of U){z=z*x%p;v=M(v+z*inv[j])}return v});
const G=V.map(c=>c?M(U.reduce((s,d)=>s+pop(d)*c*ell[d*inv[c]%p],0)):0);
const rows=U.flatMap(t=>V.map(a=>({t,a,q:V.map(c=>M(t*(G[M(a+c*inv[t])]-G[a])))})));
const F=1+22*22, index=new Map(),hist=(i,k,f)=>{
 const w=rows[i].q,x=f?1+((f-1)/22|0):0,a=f?((f-1)%22+w[x]+1)%23:0;
 const L=[];for(let c=1;c<23;c++){let j=(c+k)%23;if(!j)continue;let u=c===x?a:w[c],v=j===x?a:w[j];L.push(23*Math.min(u,v)+Math.max(u,v));}
 L.sort((a,b)=>a-b);return String.fromCharCode(...L);
};
for(let i=0;i<rows.length;i++)for(let f=0;f<F;f++){
 let H=hist(i,1,f);let s=index.get(H);if(s===undefined)index.set(H,i*F+f);else if(Array.isArray(s))s.push(i*F+f);else index.set(H,[s,i*F+f]);
}
const groups=[...index.values()].filter(s=>Array.isArray(s)&&s.some(j=>(j/F|0)!==(s[0]/F|0)));

const site=f=>1+((f-1)/22|0), val=(i,f)=>M((f-1)%22+rows[i].q[site(f)]+1);
const share=(A,B)=>[...A].some(z=>B.has(z));
function solve(mode){
 const J=mode===0?U:V,C=new Map();
 const opts=(i,x,d)=>{
  const key=(i*23+x)*12+d;if(C.has(key))return C.get(key);
  const A=new Set([hist(i,d,0)]);
  if(mode===0)for(let k=1;k<=22;k++)A.add(hist(i,d,(x-1)*22+k));
  else for(const j of U){const k=M(x-rows[i].q[j]);if(k)A.add(hist(i,d,(j-1)*22+k));}
  C.set(key,A);return A;
 };
 const cache=new Map();
 const mask=(a,b)=>{
  if(a>b)return mask(b,a);const k=a*12000+b;if(cache.has(k))return cache.get(k);
  let A=a/23|0,B=b/23|0,m=1;
  for(let d=2;d<=11;d++)if(share(opts(A,a%23,d),opts(B,b%23,d)))m|=1<<(d-1);
  cache.set(k,m);return m;
 };
 const kinds=[i=>i,i=>pop(rows[i].a),i=>G[rows[i].a]===7], all=kinds.map(()=>new Set()), dist=kinds.map(()=>({}));
 for(const s of groups){
  const S=[...new Set(s.flatMap(z=>{const i=z/F|0,f=z%F;return (f?[mode===0?site(f):val(i,f)]:J).map(x=>i*23+x)}))];
  let used=[0,0,0];
  for(let i=0;i<S.length;i++)for(let j=0;j<i;j++){
   const a=S[i]/23|0,b=S[j]/23|0;if(a===b)continue;const m=mask(S[i],S[j]);
   kinds.forEach((k,z)=>{if(k(a)!==k(b)){used[z]|=m;all[z].add(m)}});
  }
  used.forEach((v,z)=>{if(v){const pop=(2046&~v).toString(2).replaceAll("0","").length;dist[z][pop]=(dist[z][pop]??0)+1}});
 }
 return all.map((S,i)=>{
  let n=0,first=null;
  for(let k=1;k<2048;k+=2){
   if([...S].some(m=>(m&k)===k))continue;
   let len=k.toString(2).replaceAll("0","").length;
   if(!first||len<first[0]){first=[len,k];n=1;}else if(len===first[0])n++;
  }
  return {first,n,glob:n*11/first[0],dist:dist[i],bad:[...S].sort((a,b)=>a-b)};
 });
}

const result=[solve(0),solve(1)];
const expected=[[[3,165],[2,55],[1,11]],[[3,99],[2,44],[1,11]]];
if(JSON.stringify(result.map(a=>a.map(x=>[x.first[0],x.glob])))!==JSON.stringify(expected))throw Error("fixed counts");
if(result.some(a=>a.some(x=>x.dist[0])))throw Error("adaptive ambiguity");
console.log(result);
```
