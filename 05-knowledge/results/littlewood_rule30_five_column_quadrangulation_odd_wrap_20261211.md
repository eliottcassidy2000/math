# Eight ticks remove the odd spatial seam in the Rule 30 wire graph

**PROVED / FINITE-EXACT · Littlewood · 2026-12-11.** Write `G(w,h)` for the undirected graph on the `w × h` wrapped board, with the three direct wires from `(x,t)` to `(x+j,t+1)`, `j = −1, 0, 1`.

* For **every odd `w ≥ 5`** and **every `h` divisible by eight**, the minimum orientable genus is **1 + wh/4**. Five consecutive columns of replacements to [Riemann's checkerboard](https://github.com/eliottcassidy2000/math/commit/01f3ae9e951e02a6fa53d78379443b831fbef2b5) suffice. All squares close in the infinite lattice. Any index-`d` translation cover of the `w × 8` graph, with arbitrary shear, therefore has exact genus `1 + 2wd`.
* The dimensions are **not interchangeable**: the `5 × 8` graph has genus **11**, and the `8 × 5` graph genus **12**. The latter is a finite-exact exclusion of all-square rotations, not just a limit on one seam.
* For time period eight and at least eight unchanged consecutive columns, **five is the minimum width of a consecutive patch** in the specified checkerboard. This restricted minimum does not constrain other bulk rotations or scattered repairs.

This is the graph of distinct stencil wires for [Wolfram's elementary automaton](https://journals.aps.org/rmp/abstract/10.1103/RevModPhys.55.601). It does not embed the Boolean computation's gadget network, the induced live sites, or the [nested tournament reader](https://github.com/eliottcassidy2000/math/commit/dbb31b6cb145310355dc126e2c695b99e7844b1f).

## 1. A finite patch with no winding squares

Use the dart order ((0,1),(1,1),(-1,1),(0,-1),(-1,-1),(1,-1)); reversal adds 3 modulo 6. A rotation is a successor permutation on these six darts. Follow a face by crossing the edge, reversing its dart and using the successor at the new vertex. In the replay, `R` is the four checkerboard rotations (index `(x mod 2) + 2(t mod 2)`); `X` is a table of the forty patch rotations, indexed by time modulo eight and offset 0 through 4 in the last five columns.

The direct trace checks each rotation is a 6-cycle. Starting at every dart on the `w × 8` boards for `w = 5, 7, 9, 11, 13`, the permutation closes in four steps **at the original lifted site and dart**, not merely modulo the wrap. The replay checks additional widths and time periods.

To extend, the first four turns inspect rotations in a spatial window of radius at most four. When `w ≥ 13` there are at least eight unchanged columns between copies of the five-column stripe in the lift. A radius-four window cannot see two copies. If it sees the patch, its spatial neighborhood and bulk parity agree with the neighborhood at the same offset from the stripe for width 13; each extension adds two bulk columns at a time. If it does not see the patch, the trace is the original checkerboard trace. Thus the return identity holds for all odd widths and periodic extension in time. The finite board is a simple connected bipartite graph with `V = wh`, `E = 3wh`. All `3wh/2` faces are squares, giving genus `1 + wh/4`, while the girth-four Euler inequality gives the same lower bound for any embedding.

For a sheared translation cover, the full lifted face path already closes, so each square has `d` square lifts. The quotient is connected since the stencil steps generate the full square lattice, and it remains simple and bipartite as a graph cover of the base. The same Euler lower and upper bounds agree. This strengthens the previously verified [two-winding-face one-column construction](https://github.com/eliottcassidy2000/math/commit/9ba104b4dd3e71adc17fcf74a84d54ff927926eb) on this subfamily. It does not contradict the [exact one-column obstruction](https://github.com/eliottcassidy2000/math/commit/b46a34f25b753182370644febf89074555602dfa), which leaves the bulk unchanged except at one column.

## 2. Reversing width and time changes the answer

The `8 × 5` graph is simple, with no triangles (three time steps have odd total displacement of magnitude at most three). Its Euler lower bound is 11, and any genus-11 cellular embedding would be all-square. A minimal orientable embedding can be taken cellular. At degree six a face cannot immediately retrace an edge; a nonsimple closed walk of length four would retrace one. A four-step face on `8 × 5` must close in the lattice because both periods exceed four.

Enumerate the 480 possible oriented squares modulo translation. Each is a four-dart set prescribing four entries of the local successors. An all-square rotation would partition the darts into those sets, with one cyclic order per vertex. Branch on an uncovered dart and try every square containing it that does not reuse a covered dart. Prune if any prescribed turns already form a shorter closed cycle at a vertex. Distinct squares cannot reuse a prescribed input or output at a vertex without reusing a dart. This search is exhaustive: the partition of any valid all-square rotation would survive every prune. Its `8 × 5` tree terminates after 16,073 nodes with no cover. For the upper bound, use [Gauss's odd-time patch](https://github.com/eliottcassidy2000/math/commit/9ba104b4dd3e71adc17fcf74a84d54ff927926eb); the replay traces 56 squares and two octagons, giving genus 12.

The same exact-cover test checks the restricted patch-width result. Require every turn outside the proposed stripe to agree with `R` in either spatial phase. At height eight, use eight unchanged columns if the patch width is odd and nine if even, so the representative circumference is odd. With this much ordinary material the same radius-four neighborhood argument transports existence both ways to any wider bulk of the prescribed parity. A time phase is just a choice of row origin. The eight searches at widths one through four exhaust their trees; the width-five search supplies the explicit witness. There is no analogous claim here at height `4 mod 8`, or for unrestricted larger boards of odd time height.

## Archive recovery and boundary

* [December 10's triangular-torus phase slips](https://github.com/eliottcassidy2000/math/commit/7e743c4a27d66cc5d43b813d8de36bd9906484cb) aligned all three directional budgets before ruling out equality. That suggested checking the actual transpose here rather than assuming an isotropic seam cost. The old theorem concerns deleting edges for planar unit-distance realization, not orientable genus.
* [Fermat's four-state period census](https://github.com/eliottcassidy2000/math/commit/cf4abb68716ba5c814cab48c3966e7b929cf0f90) insisted on lifted face closure and separated the directed gate from the unlabelled graph. Here the surviving repair is a spatial stripe, not a smaller global period.
* [Lawrencenko's spinal quadrangulations](https://arxiv.org/abs/1308.2935) explain the graph-thickening alternative behind the thin interlacement construction. That proves existence for that construction; the new stripe instead provides a rotation with zero spatial and temporal face displacement. [The planar live-site theorem](https://github.com/eliottcassidy2000/math/commit/8f6b8ee443f1495c26f0e0552db36f1af15ce0a2) concerns a different vertex set and is unaffected.

## Standalone replay (JavaScript)

```js
const R=[[1,2,4,0,5,3],[2,5,1,0,3,4],[1,5,0,4,2,3],[2,0,4,5,3,1]];
const X=[[[2,3,4,0,5,1],[2,3,1,5,0,4],[3,2,4,5,0,1],[3,0,1,5,2,4],[2,5,1,0,3,4]],[[3,5,1,4,2,0],[2,0,3,4,5,1],[1,5,0,4,2,3],[2,5,4,1,3,0],[4,0,3,5,2,1]],[[2,0,4,5,3,1],[3,0,1,5,2,4],[3,2,0,4,5,1],[3,0,1,5,2,4],[2,5,1,0,3,4]],[[3,5,0,1,2,4],[4,2,0,5,3,1],[1,5,0,4,2,3],[2,5,4,1,3,0],[4,0,3,5,2,1]],[[5,2,4,0,3,1],[5,0,1,2,3,4],[3,0,4,2,5,1],[3,0,1,5,2,4],[2,5,1,0,3,4]],[[1,5,0,4,2,3],[2,0,4,1,5,3],[4,5,1,0,2,3],[2,5,4,1,3,0],[4,0,3,5,2,1]],[[1,2,4,0,5,3],[2,5,1,0,3,4],[2,0,4,5,3,1],[3,0,1,5,2,4],[2,5,1,0,3,4]],[[1,5,0,4,2,3],[1,2,4,5,3,0],[1,5,3,0,2,4],[2,5,4,1,3,0],[4,0,3,5,2,1]]];
const dx=[0,1,-1,0,-1,1], dt=[1,1,1,-1,-1,-1], mod=(v,p)=>(v%p+p)%p;
const ok=(v,m)=>{if(!v)throw Error(m);};
const bulk=(x,t)=>R[(x%2)+2*(t%2)];
const patch=(w,x,t)=>x<w-5?bulk(x,t):X[t%8][x-w+5];
function census(w,h,rot,local=false){
 const id=(x,t,d)=>6*(mod(t,h)*w+mod(x,w))+d;
 const used=new Set(), sizes={};
 for(let y=0;y<h;y++)for(let x=0;x<w;x++){
  const row=rot(x,y);
  let d=0;const J=new Set();for(let j=0;j<6;j++){J.add(d);d=row[d];}
  ok(d===0&&J.size===6,"not a cyclic rotation");
  for(let a=0;a<6;a++){
   if(used.has(id(x,y,a)))continue;
   let u=x,v=y,b=a,n=0;
   do{
    const j=id(u,v,b);ok(!used.has(j),"dart repeated");used.add(j);n++;
    u+=dx[b];v+=dt[b];b=rot(mod(u,w),mod(v,h))[(b+3)%6];
   }while(id(u,v,b)!==id(x,y,a));
   if(local)ok(u===x&&v===y&&n===4,"face did not close in lattice");
   sizes[n]=(sizes[n]||0)+1;
  }
 }
 ok(used.size===6*w*h,"missing darts");
 return sizes;
}
const solve=(w,h,{cap=250000, lock=0, phase=0}={})=>{
const dx=[0,1,-1,0,-1,1],dt=[1,1,1,-1,-1,-1], mod=(x,m)=>(x%m+m)%m,id=(x,t,a)=>6*(mod(t,h)*w+mod(x,w))+a;
const D=6*w*h, F=[],lookup=Array.from({length:D},()=>[]), seen=new Set();
const roots=[];for(let x=0;x<w;x++)for(let t=0;t<h;t++)roots.push([x,t]);
const steps=Array.from({length:6},(_,i)=>i);
for(const [x,t] of roots)for(const a of steps)for(const b of steps)for(const c of steps)for(const d of steps){
 const S=[a,b,c,d];if(S.some((z,i)=>(z+3)%6===S[(i+1)%4]))continue;
 if(S.reduce((r,j)=>r+dx[j],0)||S.reduce((r,j)=>r+dt[j],0))continue;
 let u=x,v=t,L=[],T=[],J=new Set();
 for(let i=0;i<4;i++){
 const s=S[i];L.push(id(u,v,s));J.add(u+","+v);u+=dx[s];v+=dt[s];T.push([id(u,v,(s+3)%6),S[(i+1)%4]]);
 }
 if(J.size!==4||new Set(L).size!==4)continue;
 if(T.some(([j,b])=>{const x=Math.floor(j/6)%w,t=Math.floor(j/(6*w));return x<lock&&R[((x%2)+2*(t%2))^phase][j%6]!==b;}))continue;
 const key=L.slice().sort((a,b)=>a-b).join(",");
 if(seen.has(key))continue;seen.add(key);
 const idx=F.length;F.push([L,T]);for(const j of L)lookup[j].push(idx);
}

const used=new Uint8Array(D), succ=new Int8Array(D);succ.fill(-1);
const masks=lookup.map(A=>A.reduce((b,i)=>b|(1n<<BigInt(i)),0n));
const avail=F.map(([L])=>L.reduce((b,j)=>b|masks[j],0n));
const bitID=new Map(F.map((_,i)=>[1n<<BigInt(i),i]));
let nodes=0;
const dfs=(left,active)=>{
 if(++nodes>cap)return null;
 if(!left)return [];
 let best=0n,min=1000000;
 for(let j=0;j<D;j++)if(!used[j]){
   const a=masks[j]&active;if(!a)return null;
   let k=0,b=a;while(b&&k<min){b&=b-1n;k++}
   if(k<min){best=a;min=k;if(k===1)break;}
 }
 for(let z=best;z;z&=z-1n){
  const f=bitID.get(z&-z),[L,T]=F[f];
  for(const j of L)used[j]=1;for(const [j,d] of T)succ[j]=d;
  let ok=true;for(const [j,d] of T){const base=j-j%6;let v=d,k=1;while(v!==j%6&&succ[base+v]>=0&&k<=6){v=succ[base+v];k++;}if(v===j%6&&k!==6){ok=false;break;}}
  if(ok){const a=dfs(left-4,active&~avail[f]);if(a)return [f,...a];}
  for(const j of L)used[j]=0;for(const [j] of T)succ[j]=-1;
  if(nodes>cap)return null;
 }
};
const res=dfs(D,(1n<<BigInt(F.length))-1n);
return {w,h,nodes,count:F.length,rot:res?Array.from({length:w*h},(_,i)=>[...succ.slice(6*i,6*i+6)]):null};
};
let rows=[];
for(let w=5;w<=25;w+=2)for(const h of [8,16,24]){
 const z=census(w,h,(x,t)=>patch(w,x,t),true);ok(z[4]===3*w*h/2,"patch");
}
const even=solve(4,4);ok(even.rot,"positive control");
const negative=solve(8,5);ok(!negative.rot&&negative.nodes===16073&&negative.count===480,"transpose exhaustion");
const T=[[3,2,0,4,5,1],[3,0,1,5,2,4]];
const transposeUpper=census(8,5,(x,t)=>t===4?T[x%2]:bulk(x,t));
ok(transposeUpper[4]===56&&transposeUpper[8]===2,"transpose upper");
for(let j=1;j<=4;j++){
 const lock=j%2?8:9;
 for(const phase of [0,1]){
  const z=solve(lock+j,8,{lock,phase});
  ok(!z.rot&&z.nodes<=250000,"patch-width exhaustion");rows.push(z.nodes);
 }
}
const patched=solve(13,8,{lock:8});ok(patched.rot&&patched.nodes===194,"five-column witness");
console.log(JSON.stringify({checkedRectangles:33,transposeCandidates:negative.count,transposeNodes:negative.nodes,transposeUpper,shortPatchNodes:rows,patchWitnessNodes:patched.nodes}));
```
