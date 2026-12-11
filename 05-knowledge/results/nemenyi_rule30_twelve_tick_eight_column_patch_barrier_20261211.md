# Twelve ticks defeat eight consecutive Rule 30 repair columns

On the direct-wire Rule 30 torus of time period 12, suppose all free rotations are in a consecutive stripe of at most eight columns, with at least eight remaining consecutive columns fixed to the checkerboard. Then **no all-square rotation exists**, for either spatial checkerboard phase. At least nine consecutive columns are necessary. For a stripe of width nine, phase 1 is also impossible; the phase-0 search with 800,000 nodes is inconclusive. This is not an unrestricted genus bound.

The new cases are the two width-eight searches. The width-seven cases independently match [Euclid's certificate](https://github.com/eliottcassidy2000/math/blob/be4af3bf56ebc6b7784d2ffdbae6d69c1b8ca56d/05-knowledge/results/euclid_rule30_four_tick_odd_width_seven_nine_deck_gap_20261211.md). The widths one through six are the [earlier Hardy certificate](https://github.com/eliottcassidy2000/math/blob/d1872fb4d8f6e747120b0e04d4c9edbfbbd3f170/05-knowledge/results/hardy_rule30_four_tick_winding_and_twelve_tick_patch_barrier_20261211.md).

| Free width | Representative width | Phase | Candidate squares | Exhausted nodes |
|---:|---:|---:|---:|---:|
| 7 | 15 | 0 | 1,032 | 584,597 |
| 7 | 15 | 1 | 1,020 | 19,324 |
| 8 | 17 | 0 | 1,188 | 531,144 |
| 8 | 17 | 1 | 1,188 | 560,550 |
| 9 | 17 | 1 | 1,308 | 561,950 |

## Reduction and certificate

Use the smallest odd circumference that leaves at least eight ordinary columns. A four-step dart walk cannot wind around either period and can only see a bounded neighborhood of a single seam copy. Inserting or removing two ordinary columns away from the stripe introduces or removes only checkerboard squares and does not change the candidate faces that meet the stripe. This proves transfer to every larger odd width with the stated amount of unchanged checkerboard. Both spatial phases are checked, and a time translation exchanges the time phases.

For a representative board list every oriented, cyclically nonbacktracking four-step orbit with zero lattice displacement and four different vertices. Discard a candidate if any turn would disagree with a fixed rotation. Select candidates by exact cover of the outgoing darts, branching at a still-uncovered dart with fewest eligible faces. The directed cover also sets each reversed incoming dart's successor exactly once. At a vertex reject if any chosen turns close a proper subcycle: a legal orientable embedding requires the six successors to form one 6-cycle. This is a sound pruning rule, and covering every outgoing dart with those local rotations would be an all-square embedding. The exhausted node counts in the table are below the caps.

In particular the patch-restricted genus is at least (3w+2) for the excluded widths: the Euler lower bound is (3w+1) and equality would be all squares. The one-column four-tick witness of Hardy, lifted periodically three times, yields (3w+3) at time period 12; its two winding squares become length-12 faces. Thus for at most eight allowed free columns, where the eight-column checkerboard condition holds, the patch-restricted minimum is bracketed between consecutive genera. This does not decide whether the lower of those two is attainable.

## Replay

This uses the exact-cover enumeration from Hardy's certificate. It checks only completed searches, including the additional phase-1 width-nine exclusion.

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


for(const [k,ph,F,V] of [[7,0,1032,584597],[7,1,1020,19324],[8,0,1188,531144],[8,1,1188,560550],[9,1,1308,561950]]){
 const lock=k%2?8:9;
 const r=solve(k+lock,12,{lock,phase:ph,cap:600000});
 if(r.rot||r.nodes!==V||r.count!==F)throw Error(JSON.stringify([k,ph,r]));
 console.log([k,ph,F,V]);
}

```
