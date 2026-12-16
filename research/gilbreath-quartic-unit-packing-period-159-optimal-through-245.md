# The literal quartic unit has a rigid short-period packing

For the [known optimal-16-flip unit](https://github.com/eliottcassidy2000/math/blob/e2fca3211d07fff82c230e2f66031e4768c182cb/research/gilbreath-odd-quartic-unit-exact-sixteen-flips.md) with support ±{35,36,54,59,65,72,76,79}, the density **7/159 is optimal among all packing periods at most 245**. Period 159 is the unique maximizing period in that range, and its seven-center packing is unique up to translation and reflection: the circular gaps are a rotation of (12,27,27,12,27,27,27). This strengthens the [published period construction](https://github.com/eliottcassidy2000/math/blob/4f87bd9b3054065a2a1fa027850cbfcc0356a91e/research/gilbreath-quartic-unit-periodic-packing-and-legal-centers.md) but does not assert the global optimum. The unrelated linear-window test bounds **every** packing, periodic or not, by at most 16 centers per 300 consecutive integer sites.

A second check concerns the unit itself, not its translates. A literal unit of 16 flips uses eight sites of each parity, all adds on one parity and drops on the other, by the [optimal odd-support lemma](https://github.com/eliottcassidy2000/math/blob/2b52dbb219fcd881e9ac5e4ff7482166557025d0/research/gilbreath-odd-newton-payment-sharp-parity-support.md). No such literal unit has span at most **62**. Under the additional restriction that both sides are reflected about a shared integer center, the known ±{36,54,72,76} versus ±{35,59,65,79} is the **unique** solution up to exchanging signs and translation with radius at most 79. This proves its optimality in the reflected family, not global span minimality.

## Packing proof and replay

Two translate centers are compatible iff their difference is not a nonzero support difference. Modulo M, first check that all 16 sites of a single translate remain distinct. All compatible center sets can be shifted to contain zero, and then the remaining vertices form a clique in the compatibility graph. The greedy coloring in the replay gives an upper bound on each remaining clique, not a heuristic estimate. For the linear window, shift the smallest center to zero, which cannot leave the window; use actual differences rather than circular ones.

```js

const S=[-79,-76,-72,-65,-59,-54,-36,-35,35,36,54,59,65,72,76,79];
function solve(M){
const mod=x=>(x%M+M)%M;
if(new Set(S.map(mod)).size<16)return null;
const bad=new Set(S.flatMap(a=>S.map(b=>mod(a-b))));
let V=Array.from({length:M},(_,i)=>i).filter(i=>!bad.has(i));
const n=V.length, A=V.map(i=>V.map(j=>!bad.has(mod(i-j))));
let count=0, best=[0], all=[];
function dfs(P,S){
 count++;
 let order=[], bounds=[],remaining=P.slice(), color=0;
 while(remaining.length){
  color++;const rem=[],used=[];
  for(let x of remaining){
   if(used.every(i=>!A[x][i])){used.push(x);order.push(x);bounds.push(color);}
   else rem.push(x);
  }
  remaining=rem;
 }
 const V0=order.slice();
 for(let i=order.length-1;i>=0;i--){
  if(1+S.length+bounds[i]<best.length)return;
  let v=V0.pop(), C=[...S,v];
  if(C.length+1>best.length){best=[0,...C.map(i=>V[i])];all=[];}if(C.length+1===best.length)all.push([0,...C.map(i=>V[i])].sort((a,b)=>a-b));
  let Q=V0.filter(j=>A[v][j]);
  if(Q.length)dfs(Q,C);
 }
}
dfs(Array.from({length:n},(_,i)=>i),[]);
return {M,best,count,all:all.filter(a=>a.length===best.length)};
}

const eligible=Array.from({length:245},(_,i)=>solve(i+1)).filter(Boolean);
const winner=eligible.filter(x=>159*x.best.length>=7*x.M);
if(winner.length!==1||winner[0].M!==159||winner[0].best.length!==7)throw Error("period range");
const gaps=a=>a.map((x,i)=>i?x-a[i-1]:159+x-a.at(-1));
const canon=g=>[g,[...g].reverse()].flatMap(h=>h.map((_,i)=>[...h.slice(i),...h.slice(0,i)].join(","))).sort()[0];
const W=winner[0].all;
if(W.length!==7||new Set(W.map(a=>canon(gaps(a)))).size!==1)throw Error("rigidity");
function solveLine(M){const bad=new Set(S.flatMap(a=>S.map(b=>a-b)));
let V=Array.from({length:M},(_,i)=>i).filter(i=>i>0&&!bad.has(i));
const n=V.length,A=V.map(i=>V.map(j=>i!==j&&!bad.has(i-j)));
let count=0,best=[0];
function dfs(P,S){
 count++;
 let order=[], bounds=[],remaining=P.slice(), color=0;
 while(remaining.length){
  color++;const rem=[],used=[];
  for(let x of remaining){
   if(used.every(i=>!A[x][i])){used.push(x);order.push(x);bounds.push(color);}
   else rem.push(x);
  }
  remaining=rem;
 }
 const V0=order.slice();
 for(let i=order.length-1;i>=0;i--){
  if(1+S.length+bounds[i]<=best.length)return;
  let v=V0.pop(), C=[...S,v];
  if(C.length+1>best.length)best=[0,...C.map(i=>V[i])];
  let Q=V0.filter(j=>A[v][j]);
  if(Q.length)dfs(Q,C);
 }
}
dfs(Array.from({length:n},(_,i)=>i),[]);
return {M,best,count};
}

if(solveLine(300).best.length!==16)throw Error("linear bound");
```

## Unit footprint check

Translate the least site to zero and allow either payment sign; swap the two masks if needed to put zero on the even side. At span 62 the first three power sums can be stored as an injective packed key. Equality of those sums converts a unit fourth binomial change into a fourth-power difference of ±24. For reflection, equality of square sums and a fourth-power difference of ±12 on the four positive radii are equivalent. Exhausting their parity-separated lists through radius 79 finds one match.

```js

function unit(span){
 const ev=Array.from({length:Math.floor(span/2)},(_,i)=>2*i+2), odd=Array.from({length:Math.ceil(span/2)},(_,i)=>i*2+1);
 const best=[];
 const seq=v=>v.map(x=>[x,x*x,x*x*x,x*x*x*x]);
 const E=seq(ev), O=seq(odd), map=new Map();const K=(a,b,c)=>a*4398046511104+b*16777216+c;
 function enumerate(A,t,cb,i=0,a=0,b=0,c=0,d=0,v=0) {if(t===0){cb(a,b,c,d,v);return;}for(let j=i;j<=A.length-t;j++){const q=A[j];enumerate(A,t-1,cb,j+1,a+q[0],b+q[1],c+q[2],d+q[3],v+2**j);}}
 enumerate(E,7,(a,b,c,d,v)=>{let k=K(a,b,c), e=map.get(k);if(!e)map.set(k,[d,v]);else if(e[0]!==d)e.push(d,v);});
 enumerate(O,8,(a,b,c,d,v)=>{let e=map.get(K(a,b,c));if(e)for(let i=0;i<e.length;i+=2)if(Math.abs(e[i]-d)===24){const A=[0,...ev.filter((_,j)=>Math.floor(e[i+1]/2**j)%2)],B=odd.filter((_,j)=>Math.floor(v/2**j)%2);best.push([Math.max(A.at(-1),B.at(-1)),A,B,Math.sign(e[i]-d)]);}});
 best.sort((a,b)=>a[0]-b[0]);return {keys:map.size,n:best.length,best:best.slice(0,20)};
}
if(unit(62).n!==0)throw Error("short unit");
function radii(par){
 const A=Array.from({length:79},(_,i)=>i+1).filter(i=>i%2===par), z=new Map();
 for(let a=0;a<A.length;a++)for(let b=a+1;b<A.length;b++)
 for(let c=b+1;c<A.length;c++)for(let d=c+1;d<A.length;d++){
  const q=[A[a],A[b],A[c],A[d]],k=q.reduce((s,n)=>s+n*n,0)*1000000000+q.reduce((s,n)=>s+n**4,0);
  if(!z.has(k))z.set(k,[]);z.get(k).push(q);
 }
 return z;
}
const E=radii(0),O=radii(1);let hit=[];
for(const [k,e] of E)for(const t of [-12,12])for(const a of e)for(const b of O.get(k+t)??[])hit.push([a,b]);
if(JSON.stringify(hit)!=="[[[36,54,72,76],[35,59,65,79]]]")throw Error("reflected minimum");
```

This certifies independent capacity for designed slot signs, not availability on the decic chart or prime-gap realization.
