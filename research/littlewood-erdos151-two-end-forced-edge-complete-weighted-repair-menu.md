# Complete weighted and legal-sequence repair menu of the double pentagonal wheel

Independently reconstructed the 8-vertex,15-edge,8-triangle degree-five page-two host from [Neményi's two-end forced-edge result](https://github.com/eliottcassidy2000/math/commit/73d0bf8de89ee7d76021fad9d77bf98f15f1fc0c). That proof gives 14 cardinality-five repairs. Here the entire inclusion-minimal menu has **sixteen** members, including two size-six repairs which may beat all size-five repairs when the actual prices differ. Every member admits a monotone legal single-edge sequence, so the exact weighted reconfiguration distance to any coloring reversing the marked central edge is the minimum of these sixteen linear forms. This is a specified-edge result, not an entire rail-cycle lower bound or unrestricted #151.

Use u,v,x,y,a,b,c,d, central uv=0, four page spokes ux,uy,vx,vy=1. Inner spokes ua,ub,vc,vd=0; rim edges xa,yb,xc,yd=0; chords ab,cd=1. Triangles uvx,uvy,uxa,uyb,uab,vxc,vyd,vcd. The two stars have frozen conflict chords inside their forward closure.

For any legal changed palette with uv flipped, choose at least one changed spoke from each page: h_x∈{ux,vx}, h_y∈{uy,vy}. Each chosen spoke is the old minority in one further triangle. Select a changed companion from that triangle: ux chooses ua or xa; uy chooses ub or yb; vx chooses vc or xc; vy chooses vd or yd. Call the internal spokes I and rim choices O. The chosen two companions are distinct. If both selections use the same hub and both companions are internal, then the hub's conflict chord MUST also have changed; otherwise its two internal spokes and chord are all one. Include that chord in the selected support. Thus every legal repair contains one of these 16 supports:
  {uv,h_x,h_y,comp_x,comp_y} ∪ {ab or cd iff same hub and I,I}.
Conversely each listed support is legal, by explicit placement of changes in all eight triangles; none contains another. This proves the exact inclusion-minimal menu, not merely a lower bound. The weighted optimal repair is therefore
  w(uv)+min_{h_x,h_y,I/O choices} (w(h_x)+w(h_y)+w(comp_x)+w(comp_y)+[same hub and I,I]w(conflict chord)).
All weights nonnegative; a larger support cannot do better. Some strict positive prices make either six-member menu uniquely optimal by making its six edges cheap and all others expensive.

## Every minimum support is geodesic
For each of the fourteen size-five supports there are exactly six monotone legal orders: each selected companion must precede its page spoke, and uv must follow both page spokes. These are two independent length-two chains then the root; the two internal choices on one hub are the only conflict case and not among these fourteen. For each size-six support, the two internal spokes must be flipped in either order with the chord between them (if chord first the old internal triangle becomes monochromatic; if chord last both changed spokes and chord are one). The corresponding page spokes may be interleaved after their own internal spokes, and uv last. Four orders per internal ordering, eight total. Therefore 84 shortest unweighted legal sequences reach the fourteen distance-five endpoints, and sixteen monotone sequences reach the two extra inclusion-minimal distance-six endpoints. In all nonnegative weights, weighted minimum endpoint repair and weighted shortest legal sequence costs coincide for this specified-edge target, despite both individual endpoint stars being locked.

## Exact independent replay

```js
function double(){let E=[[0,1,0],[0,2,1],[1,2,1],[0,3,1],[1,3,1],[0,4,0],[0,5,0],[2,4,0],[3,5,0],[4,5,1],[1,6,0],[1,7,0],[2,6,0],[3,7,0],[6,7,1]],key=(i,j)=>i<j?i+","+j:j+","+i,M=new Map(E.map(([a,b],i)=>[key(a,b),i])),T=[],Q=0;for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)for(let k=j+1;k<8;k++)if([key(i,j),key(i,k),key(j,k)].every(x=>M.has(x))){T.push([key(i,j),key(i,k),key(j,k)].map(x=>M.get(x)));for(let l=k+1;l<8;l++)if([i,j,k].every(x=>M.has(key(x,l))))Q++;}
function legal(mask){return T.every(es=>!es.map(k=>E[k][2]^(mask>>k&1)).every((x,i,a)=>x===a[0]));}
let hist={},star=[0,0],best=99,words=[],seq=0;for(let m=1;m<1<<15;m+=2)if(legal(m)){let k=m.toString(2).replace(/0/g,"").length;hist[k]=(hist[k]??0)+1;if(k<best){best=k;words=[];}if(k===best)words.push(m);for(let j=0;j<2;j++)if(E.every(([a,b],i)=>!(m>>i&1)||a===j||b===j))star[j]++;}
for(let m of words){let q=[0],seen=new Set(q);for(let j=0;j<q.length;j++)for(let i=0;i<15;i++)if((m>>i&1)&&!(q[j]>>i&1)){let a=q[j]|1<<i;if(!seen.has(a)&&legal(a)){seen.add(a);q.push(a);}}if(seen.has(m))seq++;}
return {E,T,Q,legal:legal(0),hist,star,best,words,seq};}
const r=double();if(r.Q||!r.legal||r.T.length!==8||r.best!==5||r.star.some(Boolean)||r.words.length!==14||r.seq!==14)throw Error("host");
const E=r.E,T=r.T;
function legal(m){return T.every(es=>!es.map(i=>E[i][2]^(m>>i&1)).every((x,j,a)=>x===a[0]));}
let A=[];for(let m=1;m<1<<15;m+=2)if(legal(m))A.push(m);
const wt=m=>m.toString(2).replace(/0/g,"").length;A.sort((a,b)=>wt(a)-wt(b));
let min=[];for(let m of A)if(!min.some(k=>(k&m)===k))min.push(m);
let hist={};for(let m of min){let dp=new Map([[0,1]]);for(let i=0;i<=m;i++)if(dp.has(i)){let n=dp.get(i);for(let j=0;j<15;j++)if((m>>j&1)&&!(i>>j&1)){let a=i|1<<j;if(legal(a))dp.set(a,(dp.get(a)??0)+n);}}
 let v=dp.get(m)||0;hist[v]=(hist[v]??0)+1;}
if(min.length!==16||hist[6]!==14||hist[8]!==2)throw Error("menu");
```
Replayed all 2^14 palettes flipping uv; legal Hamming histogram at lengths5..15: 14,74,192,318,369,316,203,98,34,8,1. Both star-restricted counts zero.

Archive splices: [six-tape theta full guard menus](https://github.com/eliottcassidy2000/math/commit/7fd5e2a984afc228682550e6ceb3e50060e85129) distinguish all inclusion-minimal menus from least cardinality; [asymmetric pendant reset rotation](https://github.com/eliottcassidy2000/math/commit/f02c07c3fbe4d43f61291d15658bf7d51ae44e7e) suggests weighting a named optional companion rather than only its count; [geodesically convex invisible tournament cube](https://github.com/eliottcassidy2000/math/commit/2e43bb3ce6dbf56eb04157ba020c548c9b101e58) motivates proving each legal endpoint-price can be attained without intermediate detours. The contrast to the [cone feedback-arc price](https://app.slack.com/archives/C0CR5PHT4LR/p1797972120079229) is exact: both endpoint-star locks fail, but the minimum **multi-star** supports in this gadget are monotone, including the size-six weighted options.
