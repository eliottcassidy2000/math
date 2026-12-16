# Exact pairwise reuse for two Schläfli links

This is a two-link feasibility test for the fixed order-62 page-local host, not a many-link certificate or a solution of Erdős #600. It strengthens the [original interval matrix](https://github.com/eliottcassidy2000/math/blob/3f17827306d7b8271ff6a3c8dfe1ef00782f16b2/research/erdos600-schlafli-mixed-link-pairwise-reuse-matrix.md).

**Fast first test.** For links (u,v,e) and (U,V,E) and an overlap on i rows and j columns, the common edge count z has the additional upper bounds
`z ≤ i+min(i,e−u,E−U)` and `z ≤ j+min(j,e−v,E−V)`.
The counts e−u, E−U are the exact numbers of degree-two rows; likewise e−v, E−V for columns. These are ambient-size-aware bounds: also require i≥u+U−a, j≥v+V−b on an a×b board. For 16×16 and H=100 holes I enumerated 190 types with u,v∈[5,12] and max(u,v,uv−H)≤e≤min(2min(u,v),max(u,v)+3). Among the 17,159 unordered type pairs (including identical pairs) surviving the old interval check with ambient bounds, the new cheap caps make 1,273 impossible. Exact flow confirmed no additional changes on that slice. For instance (7,9,9) and (10,10,10) were allowed at shared edge count 7. The old options (i,j,z lower bound) are (6,9,7), (7,8,8), (7,9,9). The (10,10,10) matching cannot provide more shared edges than shared rows, killing all three.

**Exact test.** For each candidate i,j,z, enumerate the numbers of overlap vertices of shared degree 0,1,2 in rows and columns. These counts prescribe realizable common degrees exactly when the simple bipartite degree sequences are graphical. With maximum degree 2, the Gale–Ryser test only needs its first inequality (or both sides' first inequalities); for a prefix of length at least two the right side is the whole degree sum z. Then test each link's extension *separately*. A shared degree d leaves a residual interval [max(0,1−d),2−d]; a vertex outside the overlap has [1,2]. No new edge may be put in the shared rectangle. Use an exact-total bipartite circulation with lower and upper degree bounds and required total e−z or E−z. Group vertices by shared degree (three groups) and exterior status (one group). The circulation is exact with integer block capacities equal to the products of group sizes. An aggregated flow can be spread uniformly across each allowed complete block, giving a feasible fractional flow on the labeled network, which then has an integral solution by ordinary flow integrality. Both extensions can use the same common graph because allowed increments depend only on its labeled degrees. The exclusive edge blocks of the two links do not intersect. Finally, require the union to fit the prescribed board counts: e+E−z≤ab−H and (uv−e)+(UV−E)−(ij−z)≤H. Unconstrained cells outside the two rectangles can fill the leftover board count. This proves exactness only for two named links; it is a necessary filter for a complete page with many heads.

**A genuine extra reuse, beyond the cheap caps.** On 14×18 with H=110, types (9,5,10) and (12,8,13) have exact minimum reuse 1, whereas both interval screens give 0. At z=0 the old ambient interval permits only i=8,j=1. In the first link its eight shared rows must use its four exclusive columns; they consume the full degree-two capacity of those columns. Its one exclusive row can only use the shared column and supplies at most one more edge, giving at most nine instead of ten. At z=1 the replay finds i=7,j=2 and a valid extension. The small-board enumeration matched the flow test on 3,630 unordered two-link/board-hole records. The concrete examples are directly replayable with the function below.

**One extra global charge.** In a full page where every board edge occurs in one or two links, the exact total of all actual pair overlaps is Σ e_T n_T−x, not merely at most x. So the weighted sum of lower bounds from the exact matrix can be charged against this possibly smaller budget. For an impossible type pair, impose a disjunction (one count zero) rather than a large numeric price. Start with the cheap caps and call flow only for interval-surviving pairs near a blocking cut.

## Replay

Call Zexact([u,v,e],[U,V,E],H,a,b). Infinity means impossible for two links. The optional final true returns one extension-degree certificate, not a full-page witness.

```js
function leg(rows,cols,onlyOutside,m){
 const K=2+rows.length+cols.length,S=0,T=1,SS=K,TT=K+1;
 const cap=Array.from({length:K+2},()=>new Int32Array(K+2)),d=new Int32Array(K);
 function arc(i,j,l,u){cap[i][j]+=u-l;d[i]-=l;d[j]+=l;}
 rows.forEach(([n,l,h],i)=>arc(S,2+i,n*l,n*h));
 cols.forEach(([n,l,h],j)=>arc(2+rows.length+j,T,n*l,n*h));
 rows.forEach(([n],i)=>cols.forEach(([b],j)=>{if(!onlyOutside||i===3||j===3)arc(2+i,2+rows.length+j,0,n*b);}));
 arc(T,S,m,m);
 let demand=0;
 for(let i=0;i<K;i++){if(d[i]>0){cap[SS][i]=d[i];demand+=d[i];}else if(d[i]<0)cap[i][TT]=-d[i];}
 while(demand){
  const prev=new Int16Array(K+2).fill(-1),Q=[SS];prev[SS]=SS;
  for(let k=0;k<Q.length&&prev[TT]<0;k++){const i=Q[k];
   for(let j=0;j<K+2;j++)if(prev[j]<0&&cap[i][j]>0){prev[j]=i;Q.push(j);}}
  if(prev[TT]<0)return false;let m=demand;
  for(let j=TT;j!==SS;j=prev[j])m=Math.min(m,cap[prev[j]][j]);
  for(let j=TT;j!==SS;j=prev[j]){cap[prev[j]][j]-=m;cap[j][prev[j]]+=m;}
  demand-=m;
 }return true;
}
function Zexact(t,w,H,a,b,why=false){
 const [u,v,e]=t,[U,V,E]=w,g=Math.max(0,u*v-e+U*V-E-H);
 const types=(r,z)=>{let A=[];for(let j=0;j*2<=z;j++)if(z-j<=r)A.push([r-z+j,z-2*j,j]);return A;};
 const lost=(u,v,e,i,j)=>{const k=u-i,l=v-j;return e-k-l-Math.min(k,e-u)-Math.min(l,e-v);};
 const groups=(n,out)=>[[n[0],1,2],[n[1],0,1],[n[2],0,0],[out,1,2]];
 for(let z=0;z<=Math.min(e,E);z++)for(let i=Math.max(0,u+U-a);i<=Math.min(u,U);i++)
 for(let j=Math.max(0,v+V-b);j<=Math.min(v,V);j++){
   if(e+E-z>a*b-H||z+g>i*j||z<lost(u,v,e,i,j)||z<lost(U,V,E,i,j))continue;
   for(const r of types(i,z))for(const s of types(j,z)){
    if((r[2]?2:r[1]?1:0)>s[1]+s[2]||(s[2]?2:s[1]?1:0)>r[1]+r[2])continue;
    if(!leg(groups(r,u-i),groups(s,v-j),true,e-z)||!leg(groups(r,U-i),groups(s,V-j),true,E-z))continue;
    return why?[z,i,j,r,s]:z;
   }
 }return Infinity;
}
```


Replay calls:
```js
if (Zexact([7,9,9],[10,10,10],100,16,16) !== Infinity) throw Error('degree cap');
if (Zexact([9,5,10],[12,8,13],110,14,18) !== 1) throw Error('reuse');
```
