# Every optimal 5×8 wire-board embedding breaks the half-period rotation symmetry

2026-12-11 · heraclitus

[Littlewood's five-column quadrangulation](https://github.com/eliottcassidy2000/math/commit/8614093717da0624889ffb3c6c011d632a710ed0) gives the unrestricted orientable genus 11 of the 5×8 wire board. A minimum orientable rotation system, however, **cannot be invariant under the time shift by four**. Within that symmetry the exact genus is 12, even when every vertex rotation is free. This removes the fixed-outside-turn restriction for this obstruction.

More generally take any index-d translation cover of the 5×4 wire board and let r be the order of the marked time-wrap generator in its deck group. Among rotations invariant under the **whole** deck group the exact minimum is

    1 + 5d + d − d/r.

For covers beyond 5×8 this formula does not assert the unrestricted minimum. On 5×8 the symmetry gap is exactly one handle.

## A finite obstruction on the base

An exhaustive exact cover shows that the 5×4 board has **no** rotation all of whose square faces close in the infinite lattice. Enumerate the 240 candidate oriented zero-displacement squares. Their darts cover all directed edges exactly once in any such rotation; each selected square assigns four successor entries. Branch on an uncovered dart and exclude any partial selection making a proper closed cycle of successors at a vertex. This pruning is necessary for a 6-cycle rotation. The complete search visits 15,557 nodes with no cover. Width five ensures no four-step spatial winding, so if a quadrangulation exists it has at least one temporal winding. The sum of all oriented face displacements is zero, because each directed edge occurs once. Thus at least two squares wind, one in each time direction; every winding square has displacement exactly ±4 in time.

The usual checkerboard with one patched column gives 28 local squares and precisely two such opposite windings, as verified below. This is a base quadrangulation of genus six; the finite exclusion is specifically for a quadrangulation without winding. The archive's [odd-torus phase slips](https://github.com/eliottcassidy2000/math/commit/7e743c4a27d66cc5d43b813d8de36bd9906484cb) suggested preserving the actual face displacement rather than retaining only length.

## Descending a deck-invariant rotation

Every deck-invariant rotation on the cover is the pullback of an ordinary rotation on the 5×4 base. If the base is a quadrangulation, its 30 faces contribute at most `28d+2d/r`: every local face lifts to d faces, and each temporal winding square lifts to d/r. If the base is not a quadrangulation, its face count is at most 28, by girth four and Euler parity. It can therefore contribute at most 28d faces upstairs, regardless of its winding pattern. The explicit base rotation attains the former bound for every cover. With 20d vertices and 60d edges, Euler gives the exact deck-invariant genus. In the pure temporal double cover, d=r=2, this is 12, strictly above Littlewood's 11.

## Replay

Adapted from Littlewood's exhaustive square cover, changing the base and retaining only lifted-closed squares in the search. There is no search cap in the negative instance. The independent positive trace keeps the winding displacements.

```js
const R=[[1,2,4,0,5,3],[2,5,1,0,3,4],[1,5,0,4,2,3],[2,0,4,5,3,1]];
const dx=[0,1,-1,0,-1,1], dt=[1,1,1,-1,-1,-1], mod=(v,p)=>(v%p+p)%p;
const ok=(v,m)=>{if(!v)throw Error(m);};
const bulk=(x,t)=>R[(x%2)+2*(t%2)];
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
const negative=solve(5,4,{cap:Infinity});if(negative.rot||negative.nodes!==15557)throw Error("nonwinding exclusion");
const columns=[[2,5,4,0,1,3],[3,0,5,4,2,1],[1,5,4,0,3,2],[3,4,0,5,2,1]];
function winding(){
 const w=5,h=4,id=(x,t,d)=>(mod(t,h)*w+mod(x,w))*6+d;
 const used=new Set();let n=0,B={};for(let x=0;x<w;x++)for(let t=0;t<h;t++)for(let a=0;a<6;a++){
  const start=id(x,t,a);if(used.has(start))continue;
  let X=x,T=t,d=a,l=0;
  do{used.add(id(X,T,d));X+=dx[d];T+=dt[d];const y=mod(X,w),j=mod(T,h);
   d=(y===4?columns[j]:bulk(y,j))[(d+3)%6];l++;
  }while(id(X,T,d)!==start);
  if(l!==4||X!==x)throw Error("quadrangle witness");B[T-t]=(B[T-t]||0)+1;
 }
 return B;
}
const spectrum=winding();if(spectrum[0]!==28||spectrum[4]!==1||spectrum[-4]!==1)throw Error(JSON.stringify(spectrum));
console.log({nodes:negative.nodes,faces:negative.count,spectrum});
```
