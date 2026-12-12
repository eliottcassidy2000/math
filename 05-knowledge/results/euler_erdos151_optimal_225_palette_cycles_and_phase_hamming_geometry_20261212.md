# Geometry of the 216 minimum nine-phase palettes on the 81-vertex board

Use [Fermat's complete 225-red inventory](https://github.com/eliottcassidy2000/math/blob/3fde41a7f45c1bebf3b2983bf4e2cc68d4899d5c/05-knowledge/results/fermat_erdos151_connected_ternary_225_red_optima_all_directions_joint_20261212.md) and [Kaczynski's direction-tag census](https://github.com/eliottcassidy2000/math/blob/349f6ef6e8c9dd7f8056e72f13cd09fc6e3b8431/05-knowledge/results/kaczynski_erdos151_optimal_phase_direction_tag_pareto_20261212.md). Count physical Hamming distance on the 648 edge bits, without assuming any intermediate color flip is legal. This prices distances *among* the 225-red nine-phase optima; the unrestricted minimum remains a different problem.

## Period comparisons are a matrix identity before enumeration

For palettes x,y with two-dimensional covector phase spaces U,V, let c=dim(U∩V). For a fixed original direction, condition on the common phase h in F3^c. Let a_h,b_h be the red row sizes in their respective fibers of size d=3^(2−c). The two quotient phases are independent uniform inside the fiber: their joint linear map has rank 4−c, every full joint label has 3^c preimages, and only the common coordinate is constrained. Thus the distance contribution of that direction is exactly
`3^c sum_h [d(a_h+b_h)−2 a_h b_h].`
For disjoint covector spaces only the total row counts matter. All 225 palettes have seven direction row weights 3 and one weight 4; hence such a pair differs on exactly 292 edges if their doubled directions agree, or 294 if they differ. The calculation makes no sampling assumption. For a one-dimensional intersection the two 3×3 row readings must keep the marked common phase; its cross-phase minimum observed here is 228 (246 if the doubled direction agrees). Mixing the common indices would in general give the wrong pair distance.

## Exact geometry at minimal distance

The minimum distance is 36. Join two optima at exactly this distance. The resulting graph consists of **18 disjoint octagons and 72 isolated vertices**. The octagons exhaust the 144 two-tag palettes (nine octagons in each of their two kernels). The 72 isolations exhaust the three-tag palettes. The two populations are each single affine orbits under the 16 linear step-set automorphisms and their 81 translates.

On each octagon, the doubled direction cycles through the four shared directions twice. Separations 1,2,3 along either shortest walk give physical distance 36,72,108 respectively; opposite vertices have distance **126**, not 144. This is not an isometric cube or cycle. Explanation in the fixed nine-phase word: each step flips four phase bits (36 physical edges), and any three consecutive steps have disjoint flip sets. In a four-step walk to the opposite vertex exactly one bit is flipped twice, cancelling its two physical 9-edge contributions, which accounts for the shortfall 18. All other bits of that walk are used once. Globally in an octagon 16 phase bits are used, each twice: eight repeated pairs have separation three along the ring, eight separation four. Indeed spacing within any three steps prevents a third occurrence around eight steps, all total flip multiplicities are even, and each four-step walk contains exactly one cancellation. This is a marked cycle holonomy, not just a histogram of counts.

## Replay

Run the optimum enumeration from the linked tag census, retaining the tuple `{C,S,out:out.filter(x=>x.counted)}` from its `run()` instead of the summary values. The geometry routine below takes that tuple. Affine orbit checking can equivalently generate maps from images of the standard four axes, keeping invertible maps that send all eight projective directions to themselves as a set; then translate by all 81 vertices. All word bits are expanded to the 648 named start edges before that comparison.

```js

function readGeom(d){
 const {C,S,out}=d, id=x=>x.reduce((a,v,i)=>a+v*3**i,0),N=C.map(x=>id(x.map(v=>(3-v)%3))),A=C.map(x=>C.map(y=>id(x.map((v,i)=>(v+y[i])%3)))),dot=(x,y)=>C[x].reduce((a,v,i)=>a+v*C[y][i],0)%3;
 const pcs=[],byPoly=new Map(),hx=(w)=>w.toString();
 out.forEach(({i,j,witnesses},k)=>{
  const q=C.map((_,x)=>dot(i,x)+3*dot(j,x)),dual=new Set([i,N[i],j,N[j],A[i][j],N[A[i][j]],A[i][N[j]],N[A[i][N[j]]]]);
  for(const w of witnesses){const x=new Uint32Array(21),R=String(w);for(let u=0;u<648;u++)if(R[9*(u/81|0)+q[u%81]]==='1')x[u>>5]|=1<<(u&31);
   pcs.push({k,q,dual,w:R,x,i,j});}
 });
 const pop=v=>{let s=0;for(;v;v&=v-1)s++;return s;},ct={},dist=Array.from({length:216},()=>new Uint16Array(216));
 for(let i=0;i<216;i++)for(let j=i+1;j<216;j++){const x=pcs[i],y=pcs[j],c=[...x.dual].filter(v=>y.dual.has(v)).length;
  let d=0;for(let s=0;s<21;s++)d+=pop(x.x[s]^y.x[s]);const d1=x.w.match(/.{9}/g).findIndex(t=>[...t].filter(x=>x==='1').length===4),d2=y.w.match(/.{9}/g).findIndex(t=>[...t].filter(x=>x==='1').length===4);
  const l=[c,d1===d2?"same":"diff",d].join("_");ct[l]=(ct[l]??0)+1;dist[i][j]=dist[j][i]=d;}
 function conn(k){let s=new Set,tt={};for(let a=0;a<216;a++)if(!s.has(a)){let v=new Set([a]);for(const x of v)for(let z=0;z<216;z++)if(dist[x][z]&&dist[x][z]<=k)v.add(z);
  for(const w of v)s.add(w);tt[v.size]=(tt[v.size]??0)+1;}return tt;}
 const h={};for(const [u,v]of Object.entries(ct)){let a=u.split("_");let key=a.slice(0,2).join("_");(h[key]??=[]).push([+a[2],v]);}
 for(const x of Object.values(h))x.sort((a,b)=>a[0]-b[0]);
 return {pcs,h,test:[18,27,36,54,72,90,108,144,162,180,198,216].map(k=>[k,conn(k)]),dist,A,N};
}

const out0=readGeom(run());
const cnt=out0.test.find(([n])=>n===36)[1];
if(JSON.stringify(cnt)!=='{"1":72,"8":18}')throw Error("components");
const U=new Set();
for(let i=0;i<216;i++)if(!U.has(i)){
 const W=new Set([i]);for(const x of W)for(let y=0;y<216;y++)if(out0.dist[x][y]===36)W.add(y);
 for(const x of W)U.add(x);if(W.size!==8)continue;
 const L=[...W],q=[i,L.find(x=>out0.dist[x][i]===36)];
 if(L.some(x=>L.filter(y=>out0.dist[x][y]===36).length!==2))throw Error("degree");
 while(q.length<8)q.push(L.find(y=>!q.includes(y)&&out0.dist[y][q.at(-1)]===36));
 for(let a=0;a<8;a++)for(let b=a+1;b<8;b++){
  const h=Math.min(b-a,8+a-b);
  if(out0.dist[q[a]][q[b]]!==[0,36,72,108,126][h])throw Error("octagon chord");
  const t=x=>out0.pcs[x].w.match(/.{9}/g).findIndex(u=>u.split("1").length===5);
  if((t(q[a])===t(q[b]))!==(h===4))throw Error("doubled mark rotation");
 }
}
console.log(out0.h,out0.test);
```
