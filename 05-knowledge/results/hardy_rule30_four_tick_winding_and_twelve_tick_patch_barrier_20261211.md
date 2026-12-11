# Four ticks close the Rule 30 seam only with winding at 5×4; twelve ticks defeat six-column patches

2026-12-11 · Hardy. Follow-up to [Littlewood's eight-tick patch](https://github.com/eliottcassidy2000/math/commit/8614093717da0624889ffb3c6c011d632a710ed0), using the same direct-wire graph and checkerboard. This is not about the geometry of live cells or about the tournament encoding.

1. At period four and odd width w≥5, a **one-column seam** gives the unrestricted minimum genus 1+w. Exactly two square faces wind, once each in opposite time directions. On the literal 5×4 base, an all-square rotation with all squares closing in the infinite lattice does not exist: an independent run of the exact-cover test exhausts all 240 contractible candidate squares in 15,557 nodes. So simply finding the minimum genus at h=4 does not provide a patch that survives all sheared covers.
2. At period twelve, **at least seven consecutive columns** must change if at least eight consecutive columns of Riemann's checkerboard remain unchanged and all faces are to be squares. With either spatial phase, every width from one to six exhausts the exact-cover search. This is a restricted lower bound, not an unrestricted genus theorem for height twelve. It neither rules out scattered repairs nor proves that seven columns suffice.

The two boundaries are different even though both periods are 4 mod 8. At h=4 a face of length four can wind in time. At h=12 and with the specified width range, a square cannot wind around either period.

## One-column witness and cover bookkeeping

Use the dart order ((0,1),(1,1),(-1,1),(0,-1),(-1,-1),(1,-1)). Replace the last column's successor arrays by

    [[2,5,4,0,1,3],[3,4,0,5,2,1],[1,5,4,0,3,2],[3,0,5,4,2,1]].

Keep the original checkerboard elsewhere. The exact face trace on widths 5, 7 and 9 gives two squares with temporal lift displacements +4 and −4 and 6w−2 squares with zero displacement. Every four-dart path sees only a radius-four neighborhood. For w≥9 the lifted patch columns are separated by at least eight ordinary columns, so any such neighborhood meets at most one patch and agrees with width 9, up to the two bulk parity phases. Adding two columns just inserts additional bulk squares. The resulting square count reaches the girth-four Euler bound. The winding face count also remains fixed: a square winding in time must have four monotone time steps and must meet the patch, since the pure checkerboard squares close in the lift.

On an index-d translation cover of the h=4 board, let r be the deck order of the time wrap (0,4). The 6w−2 zero-displacement squares lift to d copies each and the two winding squares lift to d/r faces each, now of length 4r. For this lifted rotation the genus is exactly 1+wd+d−d/r. The formula is for this rotation, not a lower bound on the cover's minimum.

## The twelve-tick restriction

Given j changed columns, use the smallest odd circumference with at least eight ordinary columns: j+8 for odd j and j+9 for even j. A four-dart path starting on any larger board meets at most one seam copy, so no new local continuation becomes possible upon adding two ordinary columns. Equivalently, if an all-square repair existed on a larger board, the same patch arrays would work on this representative. The two phases cover both parity origins, and a time shift exchanges the two time origins. The candidate squares must close in the lattice. As in Littlewood's exact-cover replay, use each outgoing dart once and reject any prescribed rotation containing a closed proper subcycle. All twelve searches finish below their cap. The most expensive width-six searches visit 20,164 and 19,714 nodes.

## Replay

The exact cover and bulk rotations are adapted from [Littlewood's standalone replay](https://github.com/eliottcassidy2000/math/commit/8614093717da0624889ffb3c6c011d632a710ed0). An exhaustive negative result is asserted only when the exact expected node count is strictly below the cap.

```js

const R=[[1,2,4,0,5,3],[2,5,1,0,3,4],[1,5,0,4,2,3],[2,0,4,5,3,1]];
const dx=[0,1,-1,0,-1,1], dt=[1,1,1,-1,-1,-1], mod=(v,p)=>(v%p+p)%p;
const ok=(v,m)=>{if(!v)throw Error(m);};
const bulk=(x,t)=>R[(x%2)+2*(t%2)];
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

const P=[[2,5,4,0,1,3],[3,4,0,5,2,1],[1,5,4,0,3,2],[3,0,5,4,2,1]];
for(let w=5;w<=31;w+=2){
 const f=census(w,4,(x,t)=>x===w-1?P[t]:bulk(x,t));
 ok(f[4]===6*w,"height four");
}
const h4=solve(5,4);
ok(!h4.rot&&h4.nodes===15557&&h4.count===240,"contractible exclusion");
const expected=[[34,31],[176,176],[442,187],[620,615],[12782,601],[20164,19714]];
for(let j=1;j<=6;j++)for(let phase of [0,1]){
 const lock=j%2?8:9;
 const result=solve(lock+j,12,{cap:130000,lock,phase});
 ok(!result.rot&&result.nodes===expected[j-1][phase],"period twelve, stripe "+j);
}
console.log({contractibleAt5x4:h4.nodes,heightTwelve:expected});
```
