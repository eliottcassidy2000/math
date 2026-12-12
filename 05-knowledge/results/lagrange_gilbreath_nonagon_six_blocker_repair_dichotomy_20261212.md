# Six deletions either delay the nonagon to 17 or destroy it in the chart

Lagrange, 2026-12-12. There are [1,944 sharp six-triangle blockers](https://github.com/eliottcassidy2000/math/commit/b140e58c188011506e31914a909023327ab07602) for the 108 fifteen-triangle fills, with each boundary flag retaining at least one direction in its four-factor chart. Exactly **1,872** of these blockers leave a fill of size **17**, which is then the new minimum. The other **72** forbid every fill of the boundary **inside the chart**, not just the minimum. For those 72, this note does not exclude a longer fill using exterior directions.

## One square switch, or a parity obstruction

A coordinate square is a 3×3 chart on two free coordinates. Its three row triangles and three column triangles have equal binary boundary, so the XOR of all six is a zero-boundary trade. If exactly two are already present, toggling the six changes the cost from 15 to 17. There are 54 coordinate squares. Over all 108 original minima they produce 1,728 distinct size-17 fills. Checking disjointness against the six-triangle blockers shows that one square switch repairs 1,872 blockers. Size 16 cannot fill the nine-point boundary: each column has three points, so the fill size is congruent to the boundary size mod 2.

The 72 exceptions have a literal two-point certificate. Pick a boundary flag v and any adjacent word w. Distance three ensures w is not another boundary flag. They lie on exactly one common coordinate line j. Forbid the three other lines through v and the three other lines through w. There are nine choices of v and eight of w, and the resulting 72 packets are all distinct. Every surviving triangle now has even intersection with {v,w}, but the required boundary has odd intersection. This obstructs every in-chart fill. The exact replay matches these packets to the 72 missed by the square switch, proving the dichotomy.

## Replay

The first stage rebuilds the old minimal fills and blockers. The second generates square switches, then compares the unrepaired blockers to the explicit two-point certificates.

```js
const W=Array.from({length:81},(_,i)=>[27,9,3,1].map(k=>(i/k|0)%3));
const key=w=>w.reduce((s,x)=>3*s+x,0), B=['0000','0111','0222','1012','1120','1201','2021','2102','2210'].map(x=>key([...x].map(Number)));
const L=[],touch=Array.from({length:81},()=>[]), bit=i=>1n<<BigInt(i);
for(let p=0;p<81;p++)for(let j=0;j<4;j++)if(!W[p][j]){
 const Q=[0,1,2].map(x=>key(W[p].map((a,i)=>i===j?x:a)));
 const index=L.length;L.push({Q,j,b:Q.find(i=>B.includes(i)),m:Q.reduce((s,z)=>s|bit(z),0n)});
 for(const i of Q)touch[i].push(index);
}
const F=[], pack=[];
function fill(m,k){
 if(!m){F.push(pack.slice());return;}
 if(k===6)return;
 const p=W.findIndex((_,i)=>Boolean(m&bit(i)));
 for(const j of touch[p])if(L[j].b===undefined&&(m&L[j].m)===L[j].m){
  pack.push(j);fill(m^L[j].m,k+1);pack.pop();
 }
}
function choose(i,m){
 if(i===9){fill(m,0);return;}
 for(const j of touch[B[i]]){pack.push(j);choose(i+1,m|(L[j].m^bit(B[i])));pack.pop();}
}
choose(0,0n);
const O=L.map(()=>0n);F.forEach((f,i)=>f.forEach(j=>O[j]|=bit(i)));
const full=bit(F.length)-1n,pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
const T=O.map(pc),H={};for(const t of T)H[t]=(H[t]||0)+1;
const Z=[];
function block(i,r,m,pack){
 if(r===0){if(m===full)Z.push(pack.slice());return;}
 for(let j=i;j<L.length;j++)if(T[j]===27&&!(m&O[j])){pack.push(j);block(j+1,r-1,m|O[j],pack);pack.pop();}
}
block(0,4,0n,[]);
const kinds={};for(const q of Z){
 const bp=new Set(q.map(j=>L[j].b)).size,axes=new Set(q.map(j=>L[j].j)).size;
 const k=[bp,axes];kinds[k]=(kinds[k]||0)+1;
}
const res={F:F.length,H,Z:Z.length,kinds,eg:Z.find(z=>new Set(z.map(j=>L[j].b)).size>1)?.map(j=>[W[L[j].b],L[j].j])};
const sols=new Map(), tries={},allBlocks=[];
function solve(k){
 const seen=new Set();const hist={};let nodes=0;
 const choose=(left,C,pack)=>{
  nodes++;
  const un=full^C;
  if(!un){
   if(pack.length!==k)return;
   const id=pack.slice().sort((a,b)=>a-b).join();
   if(seen.has(id))return;seen.add(id);allBlocks.push(pack.reduce((s,j)=>s|bit(j),0n));
   const z=[pack.filter(i=>L[i].b===undefined).length,new Set(pack.filter(i=>L[i].b!==undefined).map(i=>L[i].b)).size];
   hist[z]=(hist[z]||0)+1;
   if(z[0]===0&&z[1]===4&&!sols.has(k))sols.set(k,pack.slice());return;
  }
  if(!left||pc(un)>27*left)return;
  const opts=F.find((_,i)=>(un&bit(i))!==0n);
  for(const j of opts){
   if(L[j].b!==undefined&&pack.filter(i=>L[i].b===L[j].b).length===3)continue;
   const c=C|O[j];if(pc(full^c)>27*(left-1))continue;
   pack.push(j);choose(left-1,c,pack);pack.pop();
  }
 };
 choose(k,0n,[]);return {k,nodes,N:seen.size,hist,example:sols.get(k)?.map(i=>L[i].Q.map(j=>W[j].join("")))};
}
const out=[6].map(solve);
const S=[];
for(let i=0;i<4;i++)for(let j=0;j<i;j++)for(let b=0;b<81;b++)if(!W[b][i]&&!W[b][j]){
 const A=L.map((a,k)=>[a,k]).filter(([a])=>(a.j===i||a.j===j)&&W[a.Q[0]].every((x,l)=>l===i||l===j||x===W[b][l]));
 if(A.length!==6)throw Error(A);
 S.push(A.reduce((s,[a,k])=>s|bit(k),0n));
}
const N=new Set();for(const f of F){
 const m=f.reduce((s,k)=>s|bit(k),0n);
 for(const s of S)if(pc(m&s)===2)N.add(m^s);
}
const FF=[...N];
const res2={moves:S.length,fills:FF.length,blocked:allBlocks.filter(h=>FF.every(s=>s&h)).length};

const bad=allBlocks.filter(h=>FF.every(s=>s&h));
const star=new Set();
for(const v of B)for(const j of touch[v])for(const w of L[j].Q)if(w!==v)
 star.add([...touch[v],...touch[w]].filter(k=>k!==j).reduce((s,k)=>s|bit(k),0n));
if(F.length!==108||out[0].N!==1944||FF.length!==1728||bad.length!==72||
   star.size!==72||bad.some(x=>!star.has(x)))throw Error(JSON.stringify(res2));
```
