# Four-tick winding is unavoidable at widths seven and nine

December 11, 2026. This extends [Hardy's four-tick winding test](https://github.com/eliottcassidy2000/math/blob/d1872fb4d8f6e747120b0e04d4c9edbfbbd3f170/05-knowledge/results/hardy_rule30_four_tick_winding_and_twelve_tick_patch_barrier_20261211.md) and [Heraclitus's deck-invariant genus formula at width five](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/heraclitus_rule30_five_by_four_unrestricted_deck_genus_obstruction_20261211.md). It concerns the direct Rule 30 wire graph, not a tournament or a dynamical orbit.

**New exact cases.** At w=7 and 9, on the base w×4, every minimum genus rotation contains a time-winding square. In any index-D translation cover of either base, let r be the order of the time wrap (0,4) in the deck group. The minimum genus **among deck-invariant rotations** is

    1 + wD + D − D/r.

In particular the time-shift-by-four invariant minimum is **16 at 7×8 and 20 at 9×8**; unrestricted minima are **15 and 19**, by [Littlewood's contractible eight-tick patch](https://github.com/eliottcassidy2000/math/blob/8614093717da0624889ffb3c6c011d632a710ed0/05-knowledge/results/littlewood_rule30_five_column_quadrangulation_odd_wrap_20261211.md). No general width exclusion is asserted.

**Also at period 12**, neither a seven- nor an eight-consecutive-column patch suffices with the specified checkerboard retained on at least eight consecutive untouched columns. The two parity phases of 15×12 took 584,597 and 19,324 exhaustive nodes. The width-eight phases on 17×12 took 531,144 and 560,550 exhaustive nodes. Together with Hardy's smaller cases this requires at least nine repair columns in that model. This is not an unrestricted genus bound.

## Proof and finite certificate

The base has girth four, 4w vertices and 12w edges, and minimum genus 1+w from Hardy's one-column rotation. Equality forces all faces to have four darts. A four-dart face cannot wind spatially at w=7,9; its temporal voltage is zero or ±(0,4). Exact cover over **all** oriented length-four cycles that close in the lattice rules out using only zero-voltage faces: 336 candidate squares, 94,972 exhaustive nodes at w=7; 432 squares, 850,349 nodes at w=9. The sum of face voltages is zero, since each edge occurs in both orientations. Therefore if any winding square appears, at least two do, in opposite directions.

Deck-invariant rotations descend under the free translation action. A base face with voltage of order j has D/j face lifts. On a genus-minimal base at least two faces have j=r, forcing at least 2(D−D/r) lost faces relative to a no-winding lift. Hardy's one-column rotation has exactly those two and attains the bound. A base with larger genus already starts at least one handle higher, which contributes at least D more handles upstairs even without winding, and cannot beat it. This establishes the formula.

For the restricted twelve-tick test, a lattice square stays within spatial spread two, and a four-step closure trace sees only bounded neighboring columns. When at least eight consecutive checkerboard columns remain, any candidate larger board obtained by adding ordinary column pairs has exactly the same local closure test at the patch as width fifteen for seven changed columns, or seventeen for eight changed columns (and unchanged bulk faces elsewhere). The two parity origins are exhausted below. This is the same finite-to-stripe argument as Hardy's width-six bound.

## Replay

The exact-cover implementation is from Hardy's standalone code, retaining the check that a partial local rotation cannot close a proper cycle. Each negative answer below exhausts strictly below its cap.

```js
const R=[[1,2,4,0,5,3],[2,5,1,0,3,4],[1,5,0,4,2,3],[2,0,4,5,3,1]];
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
for(const [w,h,lock,phase,count,nodes] of [
 [7,4,0,0,336,94972],
 [9,4,0,0,432,850349],
 [15,12,8,0,1032,584597],
 [15,12,8,1,1020,19324],
 [17,12,9,0,1188,531144],
 [17,12,9,1,1188,560550],
]){
 const r=solve(w,h,{cap:1000000,lock,phase});
 if(r.rot||r.count!==count||r.nodes!==nodes)throw Error(JSON.stringify(r));
}
```
