# The connected ternary host needs exactly 27 phases for a triangle-free vertex quotient

**Finite exact result for a strengthened representation, not a new red-budget optimum.** On the 81-vertex ternary Cayley board with directions 1,3,4,9,10,27,30,37, suppose the red rule is read only from the two vertex cosets of a single additive phase map, and its graph on phase labels is required to be triangle-free. The least index is **27**. At index 27 the witness below pulls back to 270 physical red edges. The established 225-red, nine-phase edge palette does not meet this stronger condition: it retains the physical direction as part of the read, or after dropping that read may have triangles in the phase graph. This also differs from the [no bipartite witness theorem](https://github.com/eliottcassidy2000/math/blob/84f2e168e6152d3323487f9965a0e90198926a3b/05-knowledge/results/riemann_erdos151_ternary_81_no_bipartite_selector_20261212.md), which is about the physical red graph without a phase hypothesis.

## Exact finite check

For phase kernel K, mark each projected image of an original triangle as a positive clause: at least one of its three phase pairs is red. Also put a negative clause on *every* three distinct phase labels: not all three pairs red, whether or not that triple lifts to a physical triangle. This is equivalent to the stated representation. There is no selected direction in K: otherwise a whole pure line projects to one label and no loopless target can hit it. Moreover refining a feasible index-one or index-three rule to index nine preserves target triangle-freeness by taking independent fibers, so the lower-bound scan need only test index nine.

For the 50 codimension-two kernels avoiding all selected directions, there are 32 with 48 projected triples, 16 with 66, and 2 with 84. All fail. The replay names a phase kernel by the common zero set of two independent normalized forms. For each projected triangle it branches on the first red edge, making earlier candidate edges blue in later branches. Every propagated red/blue unit is forced by a positive/negative clause, and the branches are exhaustive. It visits 5,192 nodes total.

The positive witness uses kernel span((0,1,2,0)), whose generator has code 21. Label the 27 cosets 0 through 26 in ascending order of their least base-three vertex. The following replay verifies its full triangle-free target, every original triangle, and its physical red count.

```js
function tryTargets(){
 const S=[1,3,4,9,10,27,30,37],r=4,V=Array.from({length:81},(_,x)=>Array.from({length:r},(_,i)=>Math.floor(x/3**i)%3));
 const id=A=>A.reduce((s,x,i)=>s+((x%3+3)%3)*3**i,0),sum=(a,b,t=1)=>id(V[a].map((x,i)=>x+t*V[b][i])),dot=(a,b)=>V[a].reduce((s,x,i)=>s+x*V[b][i],0)%3;
 const edge=new Set(S.flatMap(x=>[x,sum(0,x,-1)])),T=[];
 for(let i=0;i<81;i++)for(let j=i+1;j<81;j++)if(edge.has(sum(i,j,-1)))for(let k=j+1;k<81;k++)if(edge.has(sum(i,k,-1))&&edge.has(sum(j,k,-1)))T.push([i,j,k]);
 const reps=V.map((v,i)=>v.find(x=>x)===1?i:0).filter(Boolean), kernels=new Set(), data=[];
 for(const a of reps)for(const b of reps)if(a<b){
  const P=V.map((_,i)=>dot(a,i)+3*dot(b,i));const key=P.flatMap((x,i)=>x===0?[i]:[]).join(",");
  if(kernels.has(key)||S.some(x=>!P[x]))continue;kernels.add(key);
  const triples=[...new Map(T.map(t=>{const z=t.map(i=>P[i]).sort((a,b)=>a-b);return [z.join(),z];})).values()];
  data.push({a,b,triples});
 }

 function edgeSolve(T){
 const P=Array.from({length:9},()=>Array(9));let m=0;
 for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)P[a][b]=P[b][a]=1n<<BigInt(m++);
 function tg(t){let z=0n;for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)if(t[a]!==t[b])z|=P[t[a]][t[b]];return z;}
 const Y=T.map(tg),N=[];for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)for(let c=b+1;c<9;c++)N.push(tg([a,b,c]));
 let nd=0;
 function go(R,B){
   nd++;let changed=true,cand,best;while(changed){
    changed=false;let U=R|B;best=4;cand=0n;
    for(const t of Y)if(!(t&R)){const u=t&~B;if(!u)return null;
     if(!(u&(u-1n))){R|=u;changed=true;}
     else {const n=(u&(u-1n))&((u&(u-1n))-1n)?3:2;if(n<best){best=n;cand=u;}}
    }
    for(const t of N)if(!(t&B)){const u=t&~R;if(!u)return null;
     if(!(u&(u-1n))){B|=u;changed=true;}
    }
    if(R&B)return null;
   }
   if(!cand)return R;
   for(let c=cand;c;c&=c-1n){const a=c&-c,g=go(R|a,B);if(g!==null)return g;B|=a;}
   return null;
 }
 const x=go(0n,0n);return {nd,edges:x===null?null:P.flatMap((u,i)=>u.flatMap((b,j)=>j>i&&(b&x)?[[i,j]]:[]))};
 }
 const X=data.map(({a,b,triples})=>({a,b,t:triples.length,...edgeSolve(triples)}));
 return {total:X.length,nd:X.reduce((s,x)=>s+x.nd,0),counts:[...new Set(X.map(x=>x.t))].map(t=>[t,X.filter(x=>x.t===t).length,X.filter(x=>x.t===t&&x.edges).length]),sols:X.filter(x=>x.edges)};
}
const low=tryTargets();
if(low.total!==50||low.sols.length||low.nd!==5192)throw Error("lower-bound census");
const target=[[0,1],[0,2],[0,9],[0,18],[0,24],[1,5],[1,7],[1,10],[1,19],[2,5],[2,7],[2,12],[2,20],[2,26],[3,4],[3,6],[3,12],[3,20],[3,21],[4,8],[4,13],[4,18],[5,15],[5,17],[5,23],[6,8],[6,9],[6,24],[7,16],[7,22],[8,11],[8,26],[9,11],[9,12],[9,17],[9,22],[10,13],[10,15],[10,23],[11,14],[11,16],[11,21],[12,13],[12,15],[12,16],[13,25],[13,26],[14,17],[14,24],[15,18],[16,17],[16,19],[17,20],[17,26],[18,20],[18,21],[19,22],[19,24],[20,23],[20,25],[21,22],[21,24],[21,25],[22,26],[23,26],[24,26]];
const S=[1,3,4,9,10,27,30,37],V=Array.from({length:81},(_,x)=>Array.from({length:4},(_,i)=>Math.floor(x/3**i)%3));
const add=(x,y)=>V[x].reduce((t,a,i)=>t+(a+V[y][i])%3*3**i,0), P=V.map((_,x)=>Math.min(x,add(x,21),add(x,15)));
const lab=[...new Set(P)].sort((a,b)=>a-b);if(lab.length!==27)throw Error("kernel");
const edgeSet=new Set(S.flatMap(s=>[s,add(s,s)])),e=(i,j)=>edgeSet.has(add(i,add(j,j)));
const mark=(a,b)=>Math.min(a,b)*27+Math.max(a,b), redSet=new Set(target.map(([a,b])=>mark(a,b)));
const b=(i,j)=>redSet.has(mark(i,j)),B=(i,j)=>b(lab.indexOf(P[i]),lab.indexOf(P[j]));
let count=0, reds=0;
for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)for(let k=j+1;k<27;k++)if(b(i,j)&&b(j,k)&&b(i,k))throw Error("target triangle");
for(let i=0;i<81;i++)for(let j=i+1;j<81;j++)if(e(i,j)){
 if(B(i,j))reds++;
 for(let k=j+1;k<81;k++)if(e(i,k)&&e(j,k)){
   count++;
   if(!(B(i,j)||B(j,k)||B(i,k)))throw Error("unhit triangle");
 }
}
if(count!==864||reds!==270)throw Error("witness weights");
```
