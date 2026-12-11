# Exact one-column genus for every even height of an odd Rule 30 wrap
2026-12-11 · riemann

For odd spatial width \(w\ge5\), keep the [checkerboard rotation](riemann_rule30_direct_wires_quadrangular_genus_20261211.md) on every column except the marked seam and optimize that column arbitrarily. The exact minimum genus at every even time height \(h\ge4\) is
\[
 g_{\rm seam}=\frac{(w+1)h}{4}+2-\gcd(h/2,2).
\]
For \(4\mid h\) this agrees with [Gauss's patch](https://github.com/eliottcassidy2000/math/commit/9ba104b4dd3e71adc17fcf74a84d54ff927926eb) and [Euler's segment-count lower bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797009826238699). The new \(h\equiv2\bmod4\) case is also attained by cutting off the same four-row patch at height \(h\). Its two winding faces are length \(h+4\), not \(h\). The proof below identifies the genus that is forced by the cyclic boundary orders. It is **not** an unrestricted genus bound when other columns may also change.

## Contract the outside into a two-sided rotation map

Put the seam at \(x=0\); ordinary columns \(x=1,\ldots,w-1\) use the checkerboard rows with spatial parity \(x-1\). Follow each outgoing seam dart through the fixed rotations until it next reaches the seam, and stop at its reversed arrival dart. In order of the initial darts \(0,\ldots,5\), the pairs (time increment, arrival dart) are
\[
\begin{array}{c|rrrrrr}
t\ {\rm even}&(1,3)&(2,5)&(2,4)&(-1,0)&(0,2)&(0,1)\\
t\ {\rm odd}&(1,3)&(0,5)&(0,4)&(-1,0)&(-2,2)&(-2,1).
\end{array}
\]
The segment lengths are 1 for the vertical moves, 2 for the nonzero even time moves, and 4 for the zero moves. Each row therefore contributes 14 directed steps to the seam face walks. The faces never touching the seam are unchanged quadrangles, giving \((6wh-14h)/4=(3w-7)h/2\) such faces.

Let \(Q\) be the displayed permutation on the \(6h\) seam slots and \(P\) the product of the \(h\) arbitrary local cyclic rotations. The seam face count is the number \(f\) of cycles of \(PQ\). Interpret this as the face count of a bipartite ribbon map: a slot is an edge from its time-row vertex on the left (rotation \(P\)) to its \(Q\)-cycle vertex on the right (rotation \(Q\)). There are \(h\) vertical two-cycles and four long \(Q\)-cycles, so the map has \(2h+4\) vertices and \(6h\) edges. Its vertical incidences connect all the row vertices, so it is connected. If \(G\) denotes its genus, Euler gives
\[
 f=4h-2-2G.
\]

## Two disjoint same-order hub systems force genus

Write \(m=h/2\). Two of the long \(Q\)-cycles each attach twice to every even row, both in increasing time order around the cycle. The other two have the same description on odd rows but both in decreasing order. On each parity delete one of the two copies of each attachment. The induced ribbon subgraph is \(K_{2,m}\) with **the same cyclic neighbor order at both hubs**. The arbitrary seam rotations have disappeared from this restriction: its row vertices now have degree two and unique rotations.

A face in this hub map advances twice around the row index before returning to its original hub. It has \(\gcd(m,2)\) face walks, so its genus is \((m-\gcd(m,2))/2\). The even and odd hub maps are vertex-disjoint. Their regular neighborhoods inside the ribbon surface have disjoint symplectic handle bases, and so their genera add as a lower bound on \(G\). Therefore
\[
 f\le 3h-2+2\gcd(h/2,2).
\]
This topological lower bound covers irregular repairs as well as periodic ones.

## The same four seam rows attain both cases

Use the four rows of Gauss's rotation, indexed by \(t\bmod4\), truncated at \(h\). Under \(PQ\), each of the two length-four zero-displacement segments at each \(t\) closes itself. There are therefore \(2h\) singleton contracted faces. For each interval of three consecutive times not crossing the truncation seam there is exactly one contracted triangle using a short and two vertical segments. In terms of its minimum time \(t\), its successive slots are
\[
\begin{array}{c|lll}
t\bmod4 & \multicolumn{3}{c}{\text{triangle slots}}\\
0&(t,2)&(t+2,3)&(t+1,3)\\
1&(t,0)&(t+1,0)&(t+2,4)\\
2&(t,1)&(t+2,3)&(t+1,3)\\
3&(t,0)&(t+1,0)&(t+2,5).
\end{array}
\]
These close directly by the table. When \(4\mid h\) all \(h\) triangles descend, and the two remaining cycles are the two pure short rails of length \(h\) in the original map. When \(h\equiv2\bmod4\), there are \(h-2\) internal triangles. The positive winding starts at \((0,1)\), follows times \(0,2,\ldots,h-2\) in alternating slots 1 and 2, and then visits \((0,3),(h-1,3),(h-2,2)\) before closing. The negative winding starts with \((0,0),(1,5)\); then it follows times \(h-1,h-3,\ldots,1\) in alternating slots 4 and 5, and closes via \((h-1,0)\). Each winding uses \(m+1\) shorts and two verticals, hence has original length \(h+4\). These listed walks exhaust all seam slots. The upper value of \(f\) is attained in either parity, proving the formula.

The replay tests the segment table at every odd width through 31 and traces all faces on 160 full wrapped graphs.

```js
const R=[[1,2,4,0,5,3],[2,5,1,0,3,4],[1,5,0,4,2,3],[2,0,4,5,3,1]];
const dx=[0,1,-1,0,-1,1],dt=[1,1,1,-1,-1,-1],mod=(x,n)=>(x%n+n)%n;
function Q(t,a,w=9){
 let x=0,z=t,j=0;
 do{
  x=mod(x+dx[a],w);z+=dt[a];j++;
  if(x===0)return [z-t,(a+3)%6,j];
  a=R[mod(x-1,2)+2*mod(z,2)][(a+3)%6];
  if(j>20)throw Error("no return");
 }while(true);
}
const X=[[2,5,4,0,1,3],[3,4,0,5,2,1],[1,5,4,0,3,2],[3,0,5,4,2,1]];
const Rs=[];function perm(a,b){if(!b.length){const r=[];for(let i=0;i<6;i++)r[a[i]]=a[(i+1)%6];Rs.push(r);return;}
for(let i=0;i<b.length;i++)perm([...a,b[i]],b.filter((_,j)=>i!==j));}perm([0],[1,2,3,4,5]);
const qbank=[0,1].map(t=>Array.from({length:6},(_,a)=>Q(t,a)));
const assert=x=>{if(!x)throw Error("one-column optimum");};
for(let w=5;w<=31;w+=2)for(let t=0;t<2;t++)for(let a=0;a<6;a++)assert(Q(t,a,w).join()===qbank[t][a].join());
function faces(w,h){
 const F=new Map(),wind=new Map(),S=new Set();
 for(let t=0;t<h;t++)for(let x=0;x<w;x++)for(let a=0;a<6;a++){
  const id=(u,v,b)=>6*(mod(u,w)+w*mod(v,h))+b;
  if(S.has(id(x,t,a)))continue;
  let u=x,v=t,b=a,l=0;
  do {
   const k=id(u,v,b);assert(!S.has(k));S.add(k);u+=dx[b];v+=dt[b];l++;
   const i=mod(u,w),j=mod(v,h);
   b=(i===0?X[j%4]:R[(i-1)%2+2*(j%2)])[(b+3)%6];
  } while(id(u,v,b)!==id(x,t,a));
  F.set(l,(F.get(l)||0)+1);
  if(u!==x||v!==t){const k=[l,(u-x)/w,(v-t)/h].join();wind.set(k,(wind.get(k)||0)+1);}
 }
 return {F,wind};
}
let n=0;
for(let w=5;w<=19;w+=2)for(let h=4;h<=42;h+=2){
 const {F,wind}=faces(w,h),c=h%4?1:2,ell=h%4?h+4:h;
 const f=(3*w-1)*h/2-2+2*c;
 assert([...F.values()].reduce((a,b)=>a+b,0)===f);
 assert(1+w*h-f/2===(w+1)*h/4+2-c);
 assert(wind.size===2&&wind.get([ell,0,1].join())===1&&wind.get([ell,0,-1].join())===1);
 assert(F.size===(ell===4?1:2)&&F.get(4)===(ell===4?f:f-2));
 n++;
}
assert(n===160);

```
