# The eight-prime carrier complex is flag, but the weights are not

Extend [Cauchy's single-prime marked packing census](https://github.com/eliottcassidy2000/math/blob/96b753a952173a757ea3119d9e8e02983266c1ee/research/cauchy-gilbreath-wheel-restriction-primitive-exactness.md) on the wheel-1155, half-span-625 frame at half-gap cap 5 and local span cutoff 39. A face is a subset of the extra primes `29,31,37,41,43,47,53,59` for which some joint root residues allow a carrier across the frame. The choice of phases is existential, made anew for each face. The weight is the largest marked packing at any of its allowed phase tuples.

**Exact flag law.** The only minimal forbidden subsets are the four previously known pairs `29/37, 29/41, 29/43, 31/47`. Every clique of the compatibility graph has a simultaneous carrier. In full, the maximal faces, with their number of phase vectors and exact weights, are:

| Extra primes | Root phase vectors | Maximum |
|---|---:|---:|
| 29, 31, 53, 59 | 18 | 294,912 |
| 31, 37, 41, 43, 53, 59 | 8 | 12,288 |
| 29, 47, 53, 59 | 44 | 2,097,152 |
| 37, 41, 43, 47, 53, 59 | 8 | 49,152 |

The best weight by size is 56,623,104 at size two, 14,155,776 at three, 4,718,592 at four, 589,824 at five and 49,152 at six. Winners are the corresponding end segments of `37,41,43,47,53,59`. The six-prime winner uses one of exactly two maximizing phase vectors, (1,28,10,7,52,1) or (1,28,24,6,17,41). Its eight allowed phase tuples do not all maximize.

**What the graph forgets:** pairwise *existence* suffices in this finite carrier complex, not pairwise maximization nor compatibility of separately selected paths. At the three-prime winner, the joint optimum is **one half** of the smallest two-prime optimum and **one quarter** of the largest (the pair optima are 56,623,104, 42,467,328 and 28,311,552). This is separate from the previous 13/17 incompatible branch-register example with named windows. Here the marked factorization handles pricing only after physical and phase compatibility are applied.

**Replay.** A fixed-phase carrier exists iff the sorted list of every surviving physical site contains both endpoints and has no gap above five: taking every allowed site is a carrier, and an omitted site cannot bridge a hole. This predicate is monotone under adding primes and permits pruning. Then run the original primitive compiler with that fixed mask. Applicability follows from the cited factorization at the unchanged cap. The replay checks all 256 subsets by pruning only hereditary impossibilities; 99 subsets of size at least two survive, with 916 allowed phase tuples summed across them. The numbers concern marked packings, not unrestricted observation fibers, primality, or Gilbreath's conjecture.

```js
function autom(W,r){const ok=x=>x%3&&x%5&&x%7&&x%11,V=Array.from({length:W},(_,i)=>i).filter(ok);let S=[],seen=new Set();function go(p,E,k){if(k===r){let x=[p,...E];if(!seen.has(x.join())){seen.add(x.join());S.push(x)}return}for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));go(q,e,k+1)}}for(let p of V)go(p,[],0);let id=new Map(S.map((x,i)=>[x.join(),i])),T=S.map(([p,...E])=>{let a=Array.from({length:5},()=>[]);for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));a[e.pop()].push(id.get([q,...e].join()))}return a});return {S,T}}
const {S,T}=autom(1155,4),id=new Map(S.map((x,i)=>[x.join(),i])),W=1155;
const span=r=>((r-527+W)%W*578)%W;
function trace(start,w){let [p,...E]=start,s=0,A=[{s,state:start,t:0}];for(let g of [...w].map(Number)){p=(p+2*g)%W;s+=g;let a=[g],x=g;for(let y of E)a.push(x=Math.abs(x-y));a.pop();E=a;A.push({s,state:[p,...E],t:A.length})}return A}
let groups=[],P=[];
for(let i=0;i<S.length;i++){
 let s=span(S[i][0]);if(s<4||s>=625)continue;let M=new Map();
 function rec(i,u,w,g){if(u){let k=i+":"+w,a=M.get(k);if(a)a.paths.push(g);else M.set(k,{i,u,w,paths:[g]})}
  for(let e=0;e<5;e++)for(let j of T[i][e]){let y=S[j][1];if(u+y<=39&&s+u+y<=625)rec(j,u+y,w+e,g+y)}
 }rec(i,0,"","");
 for(let o of M.values())if(o.paths.length>1){
  o.paths.sort();
  let g={from:s,to:s+o.u,start:S[i],end:S[o.i],w:o.w,paths:o.paths};groups.push(g);
  let aa=g.paths.map(w=>trace(g.start,w)),key=x=>[x.t,x.s,...x.state].join(),B=aa.slice(1).map(a=>new Set(a.map(key))),common=aa[0].filter(x=>B.every(s=>s.has(key(x))));
  if(common.length===2)P.push(g);
 }
}

const G=new Map();for(const e of P){let i=id.get(e.start.join());if(!G.has(i))G.set(i,[]);G.get(i).push({...e,j:id.get(e.end.join()),offsets:e.paths.map(w=>{let s=e.from;return [...w].map(k=>s+=Number(k))})});}
function run(P){let good=s=>P.every(([p,r])=>(r+2*s)%p);if(!good(0)||!good(625))return 0n;const D=Array.from({length:626},()=>new Map);
function init(s,E,k){if(k===4){D[s].set(id.get([(527+2*s)%W,...E].join()),1n);return;}for(let g=1;g<=5;g++){let n=s+g,q=527+2*n;if(!good(n)||![3,5,7,11].every(q0=>q%q0))continue;let A=[g],x=g;for(let e of E)A.push(x=Math.abs(x-e));init(n,A,k+1);}}init(0,[],0);
for(let s=0;s<625;s++)for(const [i,v] of D[s]){
 function put(j,n,q){let m=D[n];if(q>(m.get(j)||0n))m.set(j,q);}
 for(const a of T[i])for(const j of a){let n=s+S[j][1];if(n<=625&&good(n))put(j,n,v);}
 for(const e of G.get(i)||[]){let c=e.offsets.filter(a=>a.every(good)).length;if(c>1)put(e.j,e.to,v*BigInt(c));}
}
let m=0n;for(const v of D[625].values())if(v>m)m=v;return m;}

const out=(()=>{
const ps=[29,31,37,41,43,47,53,59];
const B=Array.from({length:626},(_,s)=>s).filter(s=>[3,5,7,11].every(q=>(527+2*s)%q));
function carrier(C){return C[0]===0&&C.at(-1)===625&&C.every((v,i)=>!i||v-C[i-1]<=5);}
const R=ps.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>carrier(B.filter(s=>(r+2*s)%p))));
const A=new Map();
function visit(i,P,C){if(i===ps.length){if(P.length<2)return;const key=P.map(x=>x[0]).join(),M=A.get(key)||{legal:0,best:0n,pairs:[]};M.legal++;const v=run(P);if(v>M.best){M.best=v;M.pairs=[];}if(v===M.best)M.pairs.push(P.map(x=>x[1]));A.set(key,M);return;}
 visit(i+1,P,C);const p=ps[i];for(let r of R[i]){let D=C.filter(s=>(r+2*s)%p);if(carrier(D))visit(i+1,[...P,[p,r]],D);}
}
visit(0,[],B);
return [...A].map(([k,M])=>[k,M.legal,String(M.best),M.pairs]);})();
const map=new Map(out.map(x=>[x[0],x]));
const p=[29,31,37,41,43,47,53,59],bad=[],front=[],max={};
for(let m=1;m<256;m++){
 const a=p.filter((_,i)=>(m>>i)&1);if(a.length<2)continue;
 if(!map.has(a.join())&&a.every((_,i)=>a.length===2||map.has(a.filter((_,j)=>i!==j).join())))bad.push(a);
 if(map.has(a.join())&&p.every(q=>a.includes(q)||!map.has([...a,q].sort((x,y)=>x-y).join())))front.push(map.get(a.join()));
}
for(const [k,n,v,phase] of out){
 const d=k.split(",").length;if(!max[d]||BigInt(v)>BigInt(max[d][1]))max[d]=[k,v,n,phase];
}
if(out.length!==99||out.reduce((s,x)=>s+x[1],0)!==916||
 JSON.stringify(bad)!=="[[29,37],[29,41],[29,43],[31,47]]"||
 JSON.stringify(front)!=="[[\"29,31,53,59\",18,\"294912\",[[28,23,31,17]]],[\"31,37,41,43,53,59\",8,\"12288\",[[23,1,28,10,52,1],[23,1,28,24,17,41]]],[\"29,47,53,59\",44,\"2097152\",[[28,7,31,17]]],[\"37,41,43,47,53,59\",8,\"49152\",[[1,28,10,7,52,1],[1,28,24,6,17,41]]]]"||
 JSON.stringify(max)!=="{\"2\":[\"53,59\",\"56623104\",30,[[31,1],[31,15],[38,41]]],\"3\":[\"47,53,59\",\"14155776\",50,[[6,38,41],[7,31,1],[7,31,15]]],\"4\":[\"43,47,53,59\",\"4718592\",54,[[10,7,31,1],[10,7,31,15],[24,6,38,41]]],\"5\":[\"41,43,47,53,59\",\"589824\",22,[[28,24,6,17,41]]],\"6\":[\"37,41,43,47,53,59\",\"49152\",8,[[1,28,10,7,52,1],[1,28,24,6,17,41]]]}")throw Error("census");

```
