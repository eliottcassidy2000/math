# Erdős #151: an untouched degree-nine center suffices at order 43

**Theorem.** A graph of maximum degree nine and order at least 43 has a ten-set containing no ambient maximal clique of size at least two if some degree-nine vertex v lies on no free edge. A free edge is one in no triangle. There is no condition on the marks of other vertices or on the total number of free edges. This improves [the order-44 theorem](https://github.com/eliottcassidy2000/math/blob/21ac6008c7335220c75159946f144d2636a5d1cb/research/hadamard_erdos151_unmarked_center_order44_20261214.md); it does not settle order 42, the all-touched case, or unrestricted #151.

It suffices to retain v, all of S=N(v), and 33 exterior vertices. The triangles at v are retained, and safety in the induced host lifts to the original host. Use [Euler's order-43 contact screen](https://github.com/eliottcassidy2000/each-problem/blob/11e5f2e89600196c216ab740b380e24746de152b/erdos-151/untouched-center-contact-supply-order-43.md): only a three-vertex path and three disjoint edges in S remain, with total ambient degree deficit D≤1. There are w simple parents, each with one simple mate (an outsider with that single, free, S-contact); 4+D≤w≤7 by the same proof. The supply is 62−D. At most 62−D−66+w outsiders can use three or more contacts, so at least 37+D−2w use exactly two. Below we use all these exact-two representatives.

## Mark which pairs can repeat or spend a free slot

Write T for the simple parents and X=S\T. An exact-two support is unique if it has a simple endpoint, by the two-representative-plus-mate swap in the order-44 proof. Also:

1. A support with two nonsimple endpoints has at most two representatives: any three can replace the parents and every newcomer clique extends by either removed parent. Two repeated pairs cannot share an endpoint: their four representatives could replace the three parents, every newcomer clique extending by the shared parent. A link edge cannot repeat: delete only one parent and insert its two representatives; all newcomer cliques, possibly containing the retained parent, extend by the deleted parent. See also the [repeat-matching ledger](https://github.com/eliottcassidy2000/each-problem/blob/940a9148bc983ab49db263f3c8a3618557cfb822/erdos-151/marked-shadow-distinct-pairs-and-repeat-matching.md).
2. For a mixed support xr, with x nonsimple and r simple, the contact x–D_xr must be free. Otherwise replace r by D_xr and M_r: the newcomers are nonadjacent by the free parent contact of the mate, and D_xr has only the retained nonfree contact to x. In particular the mixed pair is not a link edge. All mixed representatives with the same nonsimple parent x are independent.
3. Put q_x=|T_x| where T_x is the set of simple partners of x in mixed supports. If xy is a nonsimple support, every mate M_r with r in T_x∩T_y must be freely joined to each representative D_xy. Remove x,y,r and insert D_xy,D_xr,D_yr,M_r. The first representative misses the next two because their x- and y-contacts respectively are free; those two are nonadjacent to the mate. Their possible mutual edge is nonfree. Only the free edge D_xy–M_r can stop the exchange.
4. In particular T_x∩T_y is independent in the graph F of actual free edges between simple mates. If xy has two representatives, for each mate indexed by T_x∪T_y there must be at least one free edge to one of the two representatives. To see this replace x,y,r by both representatives, a mixed representative on xr or yr, and M_r. The duplicate pair is nonadjacent (xy is not a link edge, so an exact-two representative must have a free contact somewhere on it or could simply be appended). Its members miss the mixed representative by the latter's free contact to the shared nonsimple parent. Only the two possible edges to the mate can block. Combining with the intersection charges, a doubled pair spends at least q_x+q_y distinct mate slots. This is a refinement of the [doubled-support charge](https://github.com/eliottcassidy2000/math/blob/ca96c29fe964eed16c99c17ab6d1c2d44968ec68/research/erdos151_touched_center_isolate_surcharge_20261214.md).

## The one budget shared by all three support types

Let H be the support graph on T and let W(H) count its wedges. As in the order-44 proof H contains neither triangles nor K₂,₃, and H⊆F. The exact small ceilings 9,12,14 at widths 7,8,9 and 7 at width 6 are proved [here](https://github.com/eliottcassidy2000/math/blob/8d454b59e5608009a781de7a93c5251ee2a8a158/research/erdos151_touched_neighbors_small_degree_clean_slot_savings_20261214.md). In a wedge centered at a simple parent, its center mate forces the two leaf mates not to have a free edge. Hence every such wedge needs a crossed blocker. These are distinct: the same representative and opposite mate could name two wedges only if their three sites formed an H-triangle. In a wedge centered at a nonsimple x the required crossed blockers are also distinct, since a mixed representative has only one nonsimple parent, and all pairs in T_x require such a blocker unless they already form a free mate edge in F. No blocker in these two families uses a nonsimple–nonsimple representative.

Each mate spends one slot on its parent; the degree-nine cap leaves eight. Thus a necessary budget is
```
8w ≥ W(H) + Σ_x [ binom(q_x,2) − e(F[T_x]) ] + 2e(F)
     + Σ_single xy |T_x ∩ T_y| + Σ_doubled xy (q_x + q_y).
```
This continues [Euler's cancellation for seven mates](https://github.com/eliottcassidy2000/each-problem/blob/9f3e4d2914b423fcdd5ed5d51ebb38a5fedf6998/erdos-151/order-43-seven-mates-impossible.md) and the [Hall endpoint ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/13cecb258ae19b335abe450e6a3253e245e4e043/abstract-concepts/charged-wedge-endpoint-injection.md): any single mate edge may cancel its own two slots at the two largest centers, but cannot erase debts involving different representative types.

For a lower bound, put h=max(0,37+D−2w−number of mixed or nonsimple–nonsimple representatives). Then e(H)≥h. Balance its degrees to lower-bound W(H). For the two largest q_x, combine 2e(F) with the corresponding two negative terms. Every edge coefficient is then nonnegative, so keep only H; this contributes at least 2h−Σ_top2 min(h,floor(q_x²/4)). For other x use −floor(q_x²/4), by Mantel for F. For singles use |T_x∩T_y|≥max(0,q_x+q_y−w). For each link labeling and deficit placement the replay enumerates capacities at X, counts repeated pairs with the matching rule, and then enumerates the q_x. Every pair is ruled out except these three types at w=6,D=0 before using the intersection-independence test:

* All q_x=5, three single nonsimple supports (all three pairs), and h=7. If two centers omit the same simple parent, their five common partners are independent in H, permitting at most five H-edges. Otherwise the three omitted parents are distinct. The common-partner independence for all three pairs forbids any H-edge meeting a simple site outside those three omissions, allowing at most three H-edges. Both contradict h=7.
* All q_x=6, one nonsimple support, and h=6. The six common partners would be independent, contradicting h=6.
* All q_x=6, no nonsimple support, and h=7. Only one labeling survives, with X the three-site path and T the three disjoint matching edges.

## Close the last type by adding the original center

Let x be the middle nonsimple site. Take any transversal J of the three simple matching edges, one site per pair. For every r in J, consider the ten vertices formed by v, the two ends of X, the three simple sites outside J, the three representatives D_xa for a in J, and M_r. The five retained sites in S are independent and every edge to v is nonfree. The three representatives are independent by their free contacts at x. All four newcomers avoid the retained sites and v, and the mate misses D_xr. Only a free blocker from M_r to one of the other two representatives can spoil this ten-set.

For each fixed r, J ranges over the two independent choices on each of the other simple matching edges. If neither matching edge has both its representatives freely joined to M_r, choose one missing blocker on each side and get a safe ten-set. Therefore r must spend two slots on the middle row, and the six mates spend at least 12 distinct slots there. Use this in place of the middle-row wedge lower bound. The two end rows each still require at least 15−e(F) crossed blockers, and H has at least 10 wedges by degree balancing at seven edges on six sites. Including 2e(F), the bill is at least 12+30+10=52, exceeding 48. This rules out the last type and proves the theorem.

This final exchange reads a transversal of the simple matching rather than another triangle or rectangle. Keeping v converts the two link ends and the complementary matching lattice into five compatible retained sites. It is a change of exchange, not a better weighting of the same local moves.

## Exact replay

The output rows are [w, deficit, minimum numeric bill, surviving labeled rows after the intersection-independence tests]. The lone final row is proved impossible by the transversal argument.

```js

function check43(w,D){
 const uv=[[0,1],[0,2],[3,4],[5,6],[7,8]], L=Array.from({length:9},(_,i)=>uv.flatMap(p=>p.includes(i)?p.filter(x=>x!==i):[]));
 const max=[0,0,1,2,4,5,7,9,12,14],B=(s)=>{const q=s/w|0;return w*q*(q-1)/2+(s%w)*q;};
 let rows=0,min=Infinity,packs={};
 for(let mask=0;mask<512;mask++){
  const S=L.map((_,i)=>i).filter(i=>mask>>i&1),X=L.map((_,i)=>i).filter(i=>!(mask>>i&1));
  if(S.length!==w)continue;
  for(let def=-1;def<(D?9:0);def++){
   if(D&&def<0)continue;
   const cap=X.map(x=>8-L[x].length-(def===x));
   const p=[];X.forEach((a,i)=>X.forEach((b,j)=>{if(i<j)p.push([i,j,L[a].includes(b)]);}));
   let count=new Int8Array(p.length),qn=new Int8Array(X.length);
   const baseq=X.map(x=>w-L[x].filter(z=>mask>>z&1).length);
   function mixed(i,E){
    const F=count.reduce((s,x)=>s+x,0);
    if(E+baseq.slice(i).reduce((s,x,j)=>s+Math.min(x,cap[i+j]),0)+F+max[w]<37+D-2*w)return;
    if(i<X.length){for(let q=0;q<=Math.min(cap[i],w-L[X[i]].filter(z=>mask>>z&1).length);q++){qn[i]=q;mixed(i+1,E+q);}return;}
    const h=Math.max(0,37+D-2*w-E-F);
    if(h>max[w])return;
    let cost=B(2*h)+2*h;
    const f=Array.from(qn).sort((a,b)=>b-a);
    for(let k=0;k<f.length;k++)cost+=f[k]*(f[k]-1)/2-(k>=2?Math.floor(f[k]*f[k]/4):Math.min(h,Math.floor(f[k]*f[k]/4)));
    for(let k=0;k<p.length;k++){const [a,b]=p[k];if(count[k]===1)cost+=Math.max(0,qn[a]+qn[b]-w);if(count[k]===2)cost+=qn[a]+qn[b];}
    if(cost<min)min=cost;
    if(cost>8*w)return;
    if(w===6 && ((qn.every(n=>n===6)&&F>0)||(h===7&&qn.every(n=>n===5)&&F===3)))return;
    rows++;
    const key=[h,E,F,...qn.slice().sort()].join("/");
    if(!packs[key])packs[key]={n:0,example:{S,X,def,cap:[...cap],qn:[...qn],p,count:[...count],cost}};
    packs[key].n++;
   }
   function rec(k,dups){
    if(k===p.length){mixed(0,0);return;}
    const [a,b,adj]=p[k],mask2=(1<<a)|(1<<b);
    for(let c=0;c<=Math.min(cap[a],cap[b],adj||dups&mask2?1:2);c++){
     count[k]=c;cap[a]-=c;cap[b]-=c;rec(k+1,c===2?dups|mask2:dups);cap[a]+=c;cap[b]+=c;
    }
   }
   rec(0,0);
  }
 }
 return {rows,min,packs};
}

const actual=[];
for(let D=0;D<=1;D++)for(let w=4+D;w<=7;w++){
 const a=check43(w,D);
 actual.push([w,D,a.min===Infinity?null:a.min,a.rows]);
 if(a.rows){
  const key="7/18/0/6/6/6", p=a.packs[key];
  if(w!==6||D!==0||a.rows!==1||!p||Object.keys(a.packs).length!==1||
     p.example.X.join()!=="0,1,2")throw Error(JSON.stringify(a));
 }
}
const expect=[[4,0,37,0],[5,0,41,0],[6,0,46,1],[7,0,57,0],
              [5,1,48,0],[6,1,52,0],[7,1,null,0]];
if(JSON.stringify(actual)!==JSON.stringify(expect))throw Error(JSON.stringify(actual));
console.log(actual);

```
