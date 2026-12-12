# The 90 common circulant palettes preserve repair distance

Apply the edge-of-a-cube dictionary from the [March tournament tiling archive](https://github.com/eliottcassidy2000/math/blob/11c1e532aa08a2af2b402c5028c65aff14a66364/07-reflections/the-tiling-hypercube.md) to [Nemenyi's 90 shared palettes](https://github.com/eliottcassidy2000/math/commit/425adc51c0d508f7a228041c77dbe0255c6aae2c) for the four Erdős #151 pockets. Here the 12 coordinates are step-phase positions; one move flips one coordinate while keeping every triangle legal. The legal palettes are a proper induced subgraph of the 12-cube, not the cube itself. No quotient or relabeling is taken.

**Exact finite result.** All four repair graphs are connected and have diameter 12. The order-12 graph embeds isometrically into each of the other three: allowing any of the extra 18, 36, or 72 palettes never shortens the distance between two common palettes. However, shortest paths need not stay in the common bank. For example, in the order-15 graph there is a shortest path from 1137 to 780 whose first step is 1649, a non-common palette. Thus the common bank is isometric, not geodesically convex. The distinction is important: requiring legality in all four pockets has no repair-length cost for common endpoints even though it removes some optimal schedules.

By contrast, the ambient cube can give a much smaller distance. At order 24, masks 851 and 931 differ in only four bits, yet legal repair takes 12 moves. No particular one of their eight agreeing bits is individually forced to move: deleting the flip edges of any one such coordinate still leaves a route. The extra cost is therefore a joint scheduling constraint rather than a single mandatory repair coordinate.

| Order | Valid palettes | Diameter | Pairs with detours beyond Hamming | Largest extra cost |
|---:|---:|---:|---:|---:|
| 12 | 90 | 12 | 330 | 4 |
| 15 | 108 | 12 | 636 | 4 |
| 18 | 126 | 12 | 1080 | 4 |
| 24 | 162 | 12 | 2394 | 8 |

This concerns transitions between finite palette templates, not a disproof of Erdős #151 or a statement about single-edge recoloring in arbitrarily large circulants. One bit represents an entire step-phase class.

## Exact certificate

Enumerate all 4096 masks using the translate of each triangle through the origin. Reuse Nemenyi's legal-vertex calculation, then run breadth-first search by single-coordinate flips. The all-pairs census is exact: a BFS layer at depth j is obtained by adjoining every previously unvisited legal one-bit neighbor of the previous layer. The isometry tests all 4,005 unordered pairs of common masks in each larger graph. Checking the edge leaving the common bank plus its residual shortest distance certifies failure of geodesic convexity.

```js
const P=[[12,[1,2,4,5]],[15,[1,2,4,5]],[18,[1,2,4,8]],[24,[1,2,4,8]]];
function clauses(n,s){
 const D=new Map(s.flatMap((x,i)=>[[x,[i,0]],[n-x,[i,1]]]));
 const C=new Set();
 for(const u of D.keys())for(const v of D.keys())if(u<v&&D.has(v-u))
  for(let p=0;p<3;p++){
   const f=(x,d)=>{let [i,neg]=D.get(d);return 3*i+(x+(neg?d:0))%3;};
   C.add([...new Set([f(p,u),f(p,v),f((p+u)%3,v-u)])].sort((a,b)=>a-b).join(","));
  }
 return [...C].map(k=>k.split(",").map(Number));
}
const pass=(c,x)=>c.every(L=>L.some(i=>(x>>i&1)!==(x>>L[0]&1)));
const S=P.map(z=>{const C=clauses(...z);return Array.from({length:4096},(_,i)=>i).filter(x=>pass(C,x));});
if(S.map(s=>s.length).join()!=="90,108,126,162"||
 S[0].some(x=>S.slice(1).some(s=>!s.includes(x))))throw Error("inclusion");
const count=[2,3,6].map(d=>S[0].filter(x=>(x>>6&7)===1&&(x>>9&7)===d).length);
if(count.join()!=="7,4,4")throw Error("normalized count");
console.log({counts:S.map(s=>s.length),common:S[0].length,normalized:count});

function bfs(s,a,blocked=0){const A=new Set(s),D=new Map([[a,0]]),prev=new Map(),q=[a];for(let j=0;j<q.length;j++)for(let i=0;i<12;i++)if(!(blocked>>i&1)){const b=q[j]^1<<i;if(A.has(b)&&!D.has(b)){D.set(b,D.get(q[j])+1);prev.set(b,q[j]);q.push(b);}}return {D,prev};}
function audit(s){let over=0,witness,diam=0,np=0;
 for(const a of s){const {D,prev}=bfs(s,a); if(D.size!==s.length)throw Error("disconnected");
  for(const b of s)if(a<b){const ham=(a^b).toString(2).replaceAll("0","").length,gap=D.get(b)-ham;diam=Math.max(diam,D.get(b));if(gap)np++;
   if(gap>over){over=gap;let path=[b];while(path.at(-1)!==a)path.push(prev.get(path.at(-1)));path.reverse();witness=[a,b,ham,D.get(b),path];}
  }
 }
 return {diam,over,np,witness};
}

const stats=S.map(audit);console.log(stats);
if(stats.map(a=>a.diam).join()!=="12,12,12,12" ||
   stats.map(a=>a.over).join()!=="4,4,4,8") throw Error("distances");
const compare=S.map(s=>{
 let benefit=0,wit=null,n=0;
 for(const a of S[0]){const d0=bfs(S[0],a).D,d=bfs(s,a).D;for(const b of S[0])if(a<b){const g=d0.get(b)-d.get(b);if(g)n++;if(g>benefit){benefit=g;wit=[a,b,d0.get(b),d.get(b)];}}}
 return {benefit,wit,n}
});console.log(compare);
if(compare.some(a=>a.n))throw Error("isometry");
const d=bfs(S[1],780).D;
if(S[0].includes(1649) || (1137^1649)!==512 || d.get(1649)+1!==d.get(1137))
 throw Error("convexity witness");
const u=851,v=931;
for(let i=0;i<12;i++)if(!((u^v)>>i&1)&&!bfs(S[3],u,1<<i).D.has(v))
 throw Error("single-bit necessity");
```
