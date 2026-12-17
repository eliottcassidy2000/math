# Every local quartic alias obstruction is conflicts plus at most two guards

Continue [Euler's exact arity-ten census](https://github.com/eliottcassidy2000/math/blob/1734403975cc49620a4797e66516397b21fb149d/research/gilbreath-quartic-alias-local-ten-mark-interaction.md). The global rule has four independent components. Each is the path
```
duplicate-left — request-left — request-right — duplicate-right
```
whose three edges are its global binary conflicts.

Across every intercept and every **inclusion-minimal** illegal local marking:

* It contains at most one global conflict in any component. Thus the selected conflict edges form a matching, using distinct components.
* Every mark outside those edges is the opposite **owner** in a component already containing an owner/request conflict. Such a mark can guard that component but cannot be itself an added request, or occur in a component with no conflict.
* There are at most two guards in total. In particular, the ten-mark cases are exactly four conflict edges with two guards, not ten irreducibly independent primary marks.

The third line is a necessary classification, not the claim that every such word is realized. There is a different arity-eight mechanism with three disjoint conflict edges and two guards, seen at 28 intercept/obstruction incidences, beside the four-conflict case with no guards. In the higher arities, the extra marks do matter to the same-intercept decision; stripping a guard is not a sound local rule. The global test still needs only the pairwise conflicts.

## Exact enumeration

For each representative of b mod 2145, list every allowed shift's 16-bit mask; intersecting containment of the marks with this list gives the admissible downset. Enumerate distinct downset maxima by phase, then its minimal excluded marks. Test each against the twelve known global edges. The table counts phase/obstruction incidences, not isolated words: globally there are 158 distinct local minimal-obstruction masks.

|Arity|Global conflict edges|Guards|Incidences|
|---:|---:|---:|---:|
|2|1|0|692|
|3|1|1|144|
|4|2|0|1218|
|5|2|1|432|
|6|3|0|974|
|7|3|1|538|
|8|3|2|28|
|8|4|0|284|
|9|4|1|197|
|10|4|2|14|

```js

const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13];
const mod=(x,p)=>(x%p+p)%p;
const V=P.map(p=>new Set(Array.from({length:p},(_,j)=>(j**4+3*j)%p)));
const bit=(s,L,Q)=>L.reduce((m,d,i)=>Q.some(p=>(s+d)%p===0)?m|1<<i:m,0);
const shifts=Array.from({length:15015},(_,s)=>s).filter(s=>bit(s,D,P)===255)
 .map(s=>[s,bit(s,D,P.slice(0,4))|(bit(s,N,P)<<8)]);
const tests=D.map((_,i)=>(1<<i)|(1<<(8+i)))
 .concat(D.slice(0,4).map((_,i)=>(1<<(8+i))|(1<<(12+i))));
const legal=Array.from({length:256},(_,e)=>e).filter(e=>!((e>>4)&e))
 .map(e=>(255^e)|(e<<8));
if(legal.length!==81)throw Error("legal pattern count");

const cache=new Map(),hist={},top=[];
for(let b=0;b<2145;b++){
 const L=[...new Set(shifts.filter(([s])=>P.every((p,i)=>V[i].has(mod(s-b,p)))).map(x=>x[1]))].sort((a,b)=>b-a);
 const M=L.filter((m,i)=>!L.slice(0,i).some(s=>(s&m)===m)),key=M.join();
 if(!cache.has(key)){
  const A=[],good=x=>M.some(s=>(s&x)===x);
  for(let x=1;x<65536;x++)if(!good(x)){
   let ok=true;for(let q=x;q;q&=q-1)if(!good(x^(q&-q))){ok=false;break;}
   if(ok)A.push(x);
  }
  cache.set(key,A);
 }
 for(const x of cache.get(key)){
  const w=x.toString(2).replace(/0/g,"").length;
  hist[w]=(hist[w]??0)+1;if(w===10)top.push([b,x.toString(16)]);
 }
}

function pop(x){let s=0;for(;x;x&=x-1)s++;return s;}
const H={}, all=new Set();
for(let b=0;b<2145;b++){
 const L=[...new Set(shifts.filter(([s])=>P.every((p,i)=>V[i].has(mod(s-b,p)))).map(x=>x[1]))].sort((a,b)=>b-a);
 const M=L.filter((m,i)=>!L.slice(0,i).some(s=>(s&m)===m));
 for(const x of cache.get(M.join())){
  all.add(x);
  const C=tests.map((t,i)=>[t,i%4]).filter(([t])=>(x&t)===t), groups=new Set(C.map(a=>a[1]));
  if(groups.size!==C.length)throw Error("two conflicts in one component");
  const U=C.reduce((m,[t])=>m|t,0), g=x^U;
  for(let i=0;i<16;i++)if((g>>i&1)&&(i>=8||!groups.has(i%4)))throw Error("not a same-component owner");
  if(pop(g)>2)throw Error("surplus guards");
  const k=pop(x)+":"+C.length;H[k]=(H[k]??0)+1;
 }
}
if(all.size!==158 || JSON.stringify(H)!=='{"10:4":14,"9:4":197,"8:4":284,"4:2":1218,"2:1":692,"6:3":974,"5:2":432,"7:3":538,"8:3":28,"3:1":144}')throw Error("profile");
```
