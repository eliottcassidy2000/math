# Twenty fixed interior gap sites, or eleven adaptive attempts, withstand one erasure

This extends [Fermat's ten-site interior-mark certificate](https://github.com/eliottcassidy2000/math/blob/3f525a72791960e6b2db6cd7d06f4011a81ccea8/research/fermat-gilbreath-hundred-panels-interior-composite-marks.md) on the same 100-panel finite census. A report gives a named strict interior gap position and optionally some positive prime divisors of the site. Erasing the physical site erases both pieces. Sites are chosen from the actual finite transcript, not obtained by a uniform prime-gap algorithm. This is not the prime-site erasure model (its fixed and adaptive minima are 18 and 10) and does not prove Gilbreath.

**Exact optima in the interior model:** 20 fixed sites, with 10 divisor receipts at that site minimum and least largest divisor 73 at both minima. With feedback, the sharp worst-case count is 11 attempted sites, without claiming an adaptive divisor-budget optimum.

## Three edges are enough to determine the answer

The eight isolated panels each need two sites, each of which must work alone after erasure. The optimal pairs below have no factor receipts unless marked with q=3:

| Ending prime | Two interior sites | Divisor at each |
|---|---|---|
| 185797 | 185547, 185549 | none |
| 361213 | 360799, 360801 | none |
| 407401 | 407373, 407375 | none |
| 790529 | 790275, 790281 | 3 |
| 1053617 | 1053613, 1053615 | none |
| 1240559 | 1240267, 1240269 | none |
| 1302017 | 1301953, 1301955 | none |
| 1446761 | 1446705, 1446711 | 3 |

For the overlap, even all factors at every site give exactly three winning pairs and no winning single: A–B, C–D, C–E, where A=435591, B=435705, C=435643, D=435689, E=435693. This is a graph of *jointly sufficient certificates*, not a graph of prime gaps. A robust triple would have to be a triangle. There is none. Of the 122 physical sites, the only robust four-sets are ABCD and ABCE. Each needs six receipts, and each has a six-receipt solution with largest factor 73:
    
    A:17,73  B:31  C:31,47  D:19 (or E:17).
    
The four isolated receipts and these six give ten. Some surviving triples rely on cross-site incompatibility of translations at the same divisor; checking single-site rejection alone is not an exact replacement.

For feedback, attempt C first in the overlap. If C is erased, read A and B. Otherwise attempt D, and if D is erased attempt E. Use all factors for those reads so each named edge works. Outside the overlap attempt one successful site per panel, with its backup only on erasure. A transcript without erasure needs at least two overlap sites and eight isolated sites. Erase the very first attempted site: the successful remainder still needs those ten sites, giving eleven as a lower bound. The strategy attains it.

## Exact replay

Construct G from [Weil's source](https://github.com/eliottcassidy2000/math/blob/0354be047fd1660b81d7229950d938bd9e826e7b/research/weil-gilbreath-hundred-panels-one-erased-physical-anchor.md) as in Fermat's replay. G contains actual primes S and candidate relative prime positions C. The overlap lists have 30 and 116 rivals. For each report make a bit mask of rivals rejected by either its strict position or its factors. For each factor q also record a mask for each forced start residue. At two reports, the additional mask consists of tapes with both residues supplied but none in common. OR all unary and pair masks to test a collection: at each q, equal imposed residues give a consistent constraint; different q combine by CRT. A prime site outside the report's support receives no constraint from it.

```js
const O=G.map(g=>g.S.flatMap((p,i)=>{
 const L=[];for(let x=p+2;x<g.S[i+1];x+=2){
  let n=x;const qs=[];
  for(let q=3;q*q<=n;q+=2)if(n%q===0){qs.push(q);while(n%q===0)n/=q;}
  if(n>1)qs.push(n);L.push({x,i,qs});
 }return L;
}));
const P=[3,4], M=new Map();
for(const a of P)for(const o of O[a]){
 const z=M.get(o.x)??{x:o.x,idx:{},qs:o.qs};z.idx[a]=o.i;M.set(o.x,z);
}
const A=[...M.values()].sort((a,b)=>a.x-b.x);
const all=(1n<<146n)-1n;
function variant(z,panels,qs){
 let mask=0n,b=0n;const rs=new Map();
 for(const q of qs)rs.set(q,new Map());
 for(const a of panels){
  const {S,C}=G[a],i=z.idx[a];
  for(const c of C){
   const bit=1n<<b++;
   if(i===undefined)continue;
   const r=S[i]-c[i];
   if(c[i+1]-c[i]<=z.x-S[i]||qs.some(q=>c.some(v=>(v+r)%q===0)))mask|=bit;
   for(const q of qs){const m=rs.get(q),k=(r%q+q)%q;m.set(k,(m.get(k)??0n)|bit);}
  }
 }return {mask,qs,rs};
}
function extra(a,b){
 let out=0n;
 for(const [q,A] of a.rs){
  const B=b.rs.get(q);if(!B)continue;
  let u=0n,v=0n,w=0n;
  for(const [k,X] of A){u|=X;w|=X&(B.get(k)??0n);}
  for(const X of B.values())v|=X;
  out|=u&v&~w;
 }return out;
}
const n=A.length,V=A.map(z=>variant(z,P,z.qs));
const E=V.map((v,i)=>V.map((w,j)=>j>i?extra(v,w):0n));
const T=new Uint8Array(n**3), key=(i,j,k)=>(i*n+j)*n+k;
const pairs=[],quads=[];let triples=0;
if(V.some(x=>x.mask===all))throw Error("unexpected single");
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
 const b=V[i].mask|V[j].mask|E[i][j];
 if(b===all)pairs.push([A[i].x,A[j].x]);
 for(let k=j+1;k<n;k++)if((b|V[k].mask|E[i][k]|E[j][k])===all){T[key(i,j,k)]=1;triples++;}
}
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(T[key(i,j,k)])
 for(let l=k+1;l<n;l++)if(T[key(i,j,l)]&&T[key(i,k,l)]&&T[key(j,k,l)])quads.push([i,j,k,l]);
const variants=(z,panels)=>Array.from({length:1<<z.qs.length},(_,m)=>variant(z,panels,z.qs.filter((_,j)=>m>>j&1)));
let checked=0,valid=0;
const opt=quads.map(ids=>{
 const vars=ids.map(i=>variants(A[i],P));const u=[];let best=[Infinity,Infinity];
 function go(i){
  if(i<4){for(const v of vars[i]){u[i]=v;go(i+1);}return;}
  checked++;
  const e=u.map((r,i)=>u.map((s,j)=>i<j?extra(r,s):0n));
  if(![[0,1,2],[0,1,3],[0,2,3],[1,2,3]].every(([i,j,k])=>
   (u[i].mask|u[j].mask|u[k].mask|e[i][j]|e[i][k]|e[j][k])===all))return;
  valid++;const q=u.flatMap(z=>z.qs),m=[q.length,Math.max(0,...q)];
  if(m[0]<best[0]||m[0]===best[0]&&m[1]<best[1])best=m;
 }go(0);return best;
});
const isolated=O.map((list,a)=>P.includes(a)?null:list.map(z=>{
 const all=(1n<<BigInt(G[a].C.length))-1n;
 const v=variants({...z,idx:{[a]:z.i}},[a]).filter(x=>x.mask===all);
 return Math.min(Infinity,...v.map(w=>w.qs.length));
}).sort((a,b)=>a-b).slice(0,2));
if(n!==122||String(pairs)!=="435591,435705,435643,435689,435643,435693"||
 triples!==519||quads.length!==2||String(opt)!=="6,73,6,73"||checked!==65536||
 valid!==1024||String(isolated.filter(Boolean))!=="0,0,0,0,0,0,1,1,0,0,0,0,0,0,1,1")
 throw Error("certificate counts");
```

The sharp gap between fixed and adaptive sites comes from a degree-two vertex in the certificate graph. The next test is whether actual interior bounds can be marked much more cheaply than factor receipts on later windows, not whether this finite bank can be mistaken for an infinite renewal.
