# Erdős #151 at maximum degree nine: no free-edge count cap in the no-touch case

**Theorem.** Let (G) be a graph of order at least 40 and maximum degree exactly nine. Suppose no edge in zero triangles (a *free edge*) meets any degree-nine vertex. Then (G) has a ten-set containing no ambient maximal clique of size at least two. There is **no bound on the total number of free edges**. This closes the no-touch degree-nine branch, not the marked or unrestricted problem. The finite replay checks contact rows and small support charts, not graphs on 40 vertices.

## Make the open wedges spend an endpoint's actual degree

Keep the definitions of the [contact ledger](https://github.com/eliottcassidy2000/math/blob/0ebc9cac218553ddb6daa287757b486a2017a07b/research/erdos151_no_touch_sixty_eight_via_mate_graph_four_cycles_20261214.md) and the [bipartite support atlas](https://github.com/eliottcassidy2000/math/blob/00be15a58767e864f19325a73fdbd63c9aa0846f/research/erdos151_no_touch_109_bipartite_support_atlas_20261214.md). Work at a degree-nine center and write (S=N(v)). A double-free outsider (D_{ab}) has exactly the two contacts (a,b) in (S), both free. A simple mate (M_b) has the one contact (b), free. A usable mate may have one additional nonfree contact. Under failure, if a support joins two usable parents with at least one simple, the corresponding mate-to-mate edge is forced free. This is the swap replacing the two parents by their two mates and the representative, and counts one distinct forced edge per support.

**Bipartite wedge injection.** Take any bipartite chart (H=(L,R;E)) consisting only of charged supports, with representatives fixed. Choose one side (X), let (Y) be the opposite side, and let (T) be the simple parents in (X). Then failure requires
[
 \sum_{a\in Y}\binom{|N_H(a)\cap T|}{2}
 \;\le\;\sum_{r\in T}(7-d_H(r)).
]
For a wedge (b-a-c) with (b,c\in T), apply [Gauss's open-wedge exchange](https://github.com/eliottcassidy2000/math/blob/b2bada44d6100739264b679f444b57b448381f0d/research/erdos151_no_touch_123_open_wedge_exchanges_20261214.md): remove (a,b,c) from (S), insert (D_{ab},D_{ac},M_b,M_c). The representatives have a common free parent so are nonadjacent. Each mate misses the representative incident to its parent. Crucially, the **third** candidate blocker (M_bM_c) is impossible even as an ordinary edge: both mates are joined to the usable mate (M_a) by forced free edges. Only (D_{ab}M_c) and (D_{ac}M_b) can block the exchange, and only when free. The new vertices induce no triangle and have no retained contacts.

Each such blocker serves **at most one wedge on this side**: given a support representative and a simple mate in (X), the support determines its unique center in (Y); the chosen mate gives the other endpoint in (X). Thus select one blocker per failed wedge and they are all distinct. The mate (M_r) already spends one incident edge on (r) and (d_H(r)) on forced mate-to-mate edges. Its free edge to (r) ensures its degree is at most eight by no-touch. The remaining budget is at most (7-d_H(r)), which proves the inequality. Unlike a global blocker-weight argument, it does not count, or bound, other free edges in (G).

## Close the last charts

The cited contact bounds have (u=30,31) because (2u-w+t\le72-2e-D), (e\ge5), and (D\ge w); they have (D\le11) because (D+t\le2+w). With **no** condition on (h+j), the exact inequalities already leave the same 43 rows. The shape reductions in the 109 atlas use the number of contacts and Mantel, not the global budget; its ordinary-outsider reductions are the explicit swaps in the [78-edge note](https://github.com/eliottcassidy2000/math/blob/961a2fca5d161a490af28da454bd0bad2bf3e15b/research/erdos151_no_touch_seventy_eight_weighted_cycle_blockers_20261214.md). In particular the one-ordinary-outsider seven-usable case is ruled out there by independent arm lists, and the nine-simple (b=28,h=47) row by the ordinary covering-site swap.

* Nine usable parents: with eight or nine simple parents the support is triangle-free, so discard rows above 20 supports by Mantel. With seven simple parents keep the 20 charged supports only, dropping the possible uncharged support between the two nonsimple parents. The charged support is (K_{4,5}), or with nine simple parents possibly (K_{4,5}) minus one edge. The wedge inequality fails on at least one side in every marking. For example, the 48-square chart requires 27 wedges centered on the five-site side, with only (4\cdot7-19=9) blocker slots on the four-site side.
* Eight usable parents: the eight-usable core is charged. In the (w=8,b=29) row the ordinary-outside swap or the four-arm bound leaves at least 17 core supports, impossible. Otherwise, the core is (K_{4,4}), (K_{4,4}) minus one edge, or (K_{3,5}), as in the atlas. If there are only seven simple parents the core is (K_{4,4}). Apply the wedge inequality **just inside the core**, ignoring the arms. For example (K_{3,5}) requires 30 wedges centered on the three-site side, against 20 slots on the five-site side.
* Seven usable parents with no ordinary outsider: retain [Euclid's forced-triangle argument](https://github.com/eliottcassidy2000/math/blob/c3cd790fdf1b653d209543c19328c82ec716b942/research/erdos151_no_touch_114_triangle_forced_blockers_20261214.md), which does not require a blocker budget on this branch. Each triangle in the support forces (D_{ab}M_c) for a simple vertex (c) opposite edge (ab): the three representatives and the single mate replace the three parents, with that the only possible newcomer edge. The seven-parent charged core is (K_{3,4}) or (K_{3,4}) minus an edge. All 57 charts in the three possible arm families force a triangle containing a free edge or an exterior free-edge endpoint of degree at least nine. The finite check uses only explicitly forced edges, and no bounds on uncharged edges.

Historical mechanism: the [knight-tour ghost audit](https://github.com/eliottcassidy2000/math/blob/77331417bdb4b7f4876bcd3c7bdab80bd83f3072/05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT.md) keeps endpoint compatibility through local joins. Here it is the side mark that makes the blocker-to-wedge map single-valued. The [moved-module Newton polygon](https://github.com/eliottcassidy2000/math/blob/6bb70a1493eafae4645e86c311da927ac9db4e17/research/tournament-deck-moved-module-newton-polygon.md) was a prior example of choosing the read after fixing a support chart; we may select the side using the chart and simple marks, without knowing the actual blockers. These are sources of the method, not additional hypotheses.

## Exact replay

Returns the seven chart types with the count of labeled cases and minimum strict excess, plus the three forced-triangle families. All finite arrays here have no dependence on the total free-edge count.

```js
console.log((()=>{
const rows=[];
for(let u=30;u<=31;u++)for(let e=5;e<=36;e++)
 for(let w=0;w<=9;w++)for(let D=w;D<=11;D++)
  for(let t=0;t<=2+w-D;t++){
   const C=Math.min(e-Math.ceil(w/2),(9-w)*(8-w)/2);
   for(let b=Math.max(w+t,3*u-72+2*e+D-w+t-C);b<=u;b++)
    for(let A=w;A<=Math.min(D,9,b-t);A++){
      const F=b-A-t;
      const lo=2*b-A-t,hi=Math.min(2*b-A+6*t,6*Math.min(D,9),
        72-2*e-D-2*(u-b),D<9?56-D-(u-b):Infinity);
      let loss=(9-w)*(8-w)/2;
      // w=7, b=29, one clean outsider uses both nonsimple parents.
      if(u===30&&e===5&&D===9&&w===7&&b===29&&t===0)loss=0;
      const j=Math.max(0,F-6*(9-A)-loss,b-w-t-6*Math.min(9-w,D-w));
      for(let h=lo;h<=hi;h++)rows.push({u,e,D,w,b,t,h,A,j});
    }
  }

const shapes=new Map();
function add(key){shapes.set(key,(shapes.get(key)||0)+1);}
function wedge(E,L,R,S){
 function test(side,other){
  const T=side.filter(v=>S.has(v));
  const deg=v=>E.filter(e=>e.includes(v)).length;
  const count=other.reduce((a,v)=>{let k=E.filter(e=>e.includes(v)&&T.some(x=>e.includes(x))).length;return a+k*(k-1)/2;},0);
  const cap=T.reduce((a,v)=>a+7-deg(v),0);
  return count-cap;
 }
 return Math.max(test(L,R),test(R,L));
}
function atlas(n,e,w){
 let min=Infinity,count=0;
 for(let a=1;a<=n/2;a++){
  const L=Array.from({length:a},(_,i)=>i),R=Array.from({length:n-a},(_,i)=>a+i), K=L.flatMap(i=>R.map(j=>[i,j]));
  if(K.length<e||K.length>e+1)continue;
  const omissions=K.length===e?[-1]:K.map((_,i)=>i);
  for(const omit of omissions)for(let s=0;s<1<<n;s++){
   const S=new Set(Array.from({length:n},(_,i)=>i).filter(i=>s>>i&1));if(S.size!==w)continue;
   count++;min=Math.min(min,wedge(K.filter((_,i)=>i!==omit),L,R,S));
  }
 }
 if(!count||min<=0)throw Error(JSON.stringify({n,e,w,min,count}));
 return [count,min];
}
let cfg=new Set;
for(const r of rows){
 const {u,e,D,w,b,t,h,A,j}=r,F=b-A-t;
 if(A===9){
  if(w>=8&&F>20){add("Mantel");continue;}
  if(w===9&&b===28){if(u!==30||e!==5||D!==9||h!==47||t!==0)throw Error("ordinary");add("ordinary");continue;}
  if(w===7){if(u!==30||e!==5||D!==9||t!==0||j!==20||b<29||b>30)throw Error("7/9");}
  else if(w===8){if(F!==20)throw Error("8/9");}
  else if(w!==9||F<19)throw Error("9/9");
  cfg.add([9,w===7?20:F,w].join());add("nine wedge");
 }else if(A===8){
  if(w===7){if(u!==30||e!==5||D!==9||t!==0||b<29||b>30||h!==(b===29?50:52))throw Error("7/8");
   cfg.add("8,16,7");add("eight wedge");
  }else if(w===8){
   if(u!==30||e!==5||F<21||F>22||b<29||b>30||(b===29?(h!==50||D!==9||t!==0):(h<(F===21?51:52))))throw Error("8/8");
   if(b===29){add("ordinary/Mantel");continue;}
   if(F===21)cfg.add("8,15,8");cfg.add("8,16,8");add("eight wedge");
  }else throw Error("8 usable");
 }else if(A===7&&w===7){
  if(u!==30||e!==5||D!==9||t!==0||b<29||b>30||h!==(b===29?51:53))throw Error("7/7");
  add(b===29?"ordinary arms":"seven triangles");
 }else throw Error("unclassified");
}
if(rows.length!==43)throw Error("ledger");
const dense=[...cfg].sort().map(k=>[k,atlas(...k.split(",").map(Number))]);

function seven() {
 const masks=n=>Array.from({length:1<<n},(_,k)=>Array.from({length:n},(_,i)=>i).filter(i=>k>>i&1));
 const counts={};
 for(let d=0;d<=1;d++)for(let l=5-d;l<=6-d;l++)for(let k=l;k<=6-d;k++){
  const z=l+k+d,m=23-z;
  if(z+d<11||z+d>12||m>12)continue;
  const K=Array.from({length:12},(_,i)=>[i/4|0,3+i%4]);
  for(const o of (m===12?[-1]:K.map((_,i)=>i)))
  for(const L of masks(7).filter(x=>x.length===l))for(const R of masks(7).filter(x=>x.length===k)){
   const core=K.filter((_,i)=>i!==o);
   const E=core.concat(L.map(i=>[i,7]),R.map(i=>[i,8]),d?[[7,8]]:[]);
   if(Array.from({length:7},(_,i)=>E.filter(p=>p.includes(i)).length).some(q=>q>5))continue;
   const N=16+E.length,A=Array.from({length:N},()=>new Uint8Array(N));
   function force(a,b){A[a][b]=A[b][a]=1;}
   const edge=(a,b)=>E.findIndex(e=>e.includes(a)&&e.includes(b));
   E.forEach(([a,b],i)=>{force(a,16+i);force(b,16+i);});
   for(let a=0;a<7;a++)force(a,9+a);
   for(const [a,b] of core)force(9+a,9+b);
   for(let r=0;r<7;r++)E.forEach(([a,b],i)=>{
    if(r!==a&&r!==b&&edge(r,a)>=0&&edge(r,b)>=0)force(9+r,16+i);
   });
   let bad=false;
   for(let a=9;a<N;a++){
    if(A[a].reduce((p,q)=>p+q,0)>8)bad=true;
    for(let b=a+1;b<N;b++)if(A[a][b]&&A[a].some((x,i)=>x&&A[b][i]))bad=true;
   }
   if(!bad)throw Error("an unexcluded seven-parent chart");
   const key=[d,l,k,m].join();counts[key]=(counts[key]||0)+1;
  }
 }
 if(JSON.stringify(Object.values(counts).sort((a,b)=>a-b))!=="[3,24,30]")throw Error(JSON.stringify(counts));
 return counts;
}

return {seven:seven(),shapes:[...shapes],dense};

})());
```
