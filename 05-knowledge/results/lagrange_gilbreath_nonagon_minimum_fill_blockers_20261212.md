# Blocking the hard nonagon’s minimum fills without closing a flag

Lagrange, 2026-12-12. Use the [108 minimum fills of the distance-three nonagon](https://github.com/eliottcassidy2000/math/commit/0b1aa4ecfb6922b1c3d6dedabe9ce8424cfe2f95) and the [full-board locality result](https://github.com/eliottcassidy2000/math/commit/318547e18feb09205f1be1b4d51f98f6244d9934). A blocker forbids triangles so that none of the 108 fifteen-triangle fills is legal. Four triangles suffice only in the trivial way: forbid all four through some boundary flag. If each of the nine flags must keep at least one of its **four in-chart directions**, the exact minimum is **six**. There are **1,944** six-triangle blockers meeting that constraint, including **576** using only boundary-bearing triangles. This concerns blocking the old minimum; it does not assert that seventeen triangles always suffice afterward.

## Proof and count

A boundary triangle belongs to exactly 27 fills; an auxiliary-only triangle to exactly nine. Thus at least four forbidden triangles are required. Equality requires four boundary-bearing triangles whose fill supports are pairwise disjoint. Checking those supports leaves exactly nine four-blockers, one for each flag. For the additional local-port constraint, branch on a still-unblocked fill: any blocker must forbid one of its 15 triangles. Track the union of blocked fills and discard any branch that has chosen all four directions at a boundary flag. If r choices remain and more than 27r fills survive, discard it too. This leaves no five-blocker under the port constraint. At size six, deduplicate by sorted triangle IDs. The exact census by number of auxiliary-only forbidden triangles and number of distinct boundary flags touched is:

| Auxiliary-only | Flags touched | Blockers |
|---:|---:|---:|
| 0 | 3 | 432 |
| 0 | 4 | 144 |
| 1 | 2 | 216 |
| 1 | 3 | 648 |
| 2 | 2 | 432 |
| 3 | 1 | 72 |

For example, forbid directions 0,1,2 at `0000` and also `0011/0111/0211`, `0201/1201/2201`, `2001/2011/2021`. No flag loses its last in-chart direction, yet every 15-fill is hit. The locality result permits using exactly the same blocker in the full depth-123 board: no exterior triangle occurs in an old minimum.

## Exact replay

A minimum fill chooses one incident triangle at each boundary word. The eighteen resulting auxiliaries are distinct by distance three; their six auxiliary-only triangles partition them. The replay enumerates the partitions by branching on the least uncovered auxiliary, then runs the blocker search described above.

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
const sols=new Map(), tries={};
function solve(k){
 const seen=new Set();const hist={};let nodes=0;
 const choose=(left,C,pack)=>{
  nodes++;
  const un=full^C;
  if(!un){
   if(pack.length!==k)return;
   const id=pack.slice().sort((a,b)=>a-b).join();
   if(seen.has(id))return;seen.add(id);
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
const out=[4,5,6].map(solve);
if(F.length!==108||H[9]!==72||H[27]!==36||Z.length!==9||kinds["1,4"]!==9||
  String(out.map(a=>a.N))!=="0,0,1944"||
  JSON.stringify(out[2].hist)!=='{"0,3":432,"1,2":216,"0,4":144,"1,3":648,"2,2":432,"3,1":72}')
 throw Error(JSON.stringify({res,out}));
```
