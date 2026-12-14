# Erdős #151: degree-nine no-touch, with no free-edge cap

**Restricted theorem.** Every graph on at least 40 vertices with maximum degree nine, in which no edge belonging to no triangle meets a degree-nine vertex, has a ten-vertex set containing no ambient maximal clique of size at least two. There is **no restriction on the total number of free edges**. This closes the degree-nine no-touch branch, not the marked case or full #151.

## The six-support contradiction

As in the [contact ledger](https://github.com/eliottcassidy2000/math/blob/0ebc9cac218553ddb6daa287757b486a2017a07b/research/erdos151_no_touch_sixty_eight_via_mate_graph_four_cycles_20261214.md), use the nine-neighborhood S of a maximum-degree vertex, a simple mate M_a whose only S-contact is the free edge to a, and a support ab represented by an outsider D_ab whose only S-contacts are the two free edges to a and b. Assume there is no safe ten-set. Every support between two simple parents forces the edge between their mates to be free: otherwise the two mates and the representative safely replace the two parents.

Suppose the support graph on simple parents contains K_(s,t) with parts L and R. For each support ab with a in L and b in R, mark its representative **left** if it has a free edge to some M_a' with a' in L, and **right** if it has a free edge to some M_b' with b' in R. A representative cannot carry both marks. Indeed those two mates are joined by a forced free edge from the complete bipartite chart, and the three edges would form a triangle.

For a fixed a in L and distinct b,c in R, use the [open-wedge exchange](https://github.com/eliottcassidy2000/math/blob/b2bada44d6100739264b679f444b57b448381f0d/research/erdos151_no_touch_123_open_wedge_exchanges_20261214.md): replace a,b,c with D_ab,D_ac,M_b,M_c. The two leaf mates are **nonadjacent**, because they have the common neighbor M_a and their edges to it are forced free. Thus only the two cross edges D_ab–M_c and D_ac–M_b can spoil the exchange, and one must itself be free. At most one representative in this row can lack the right mark. Interchanging the sides, at most one in each column can lack the left mark.

Consequently there must be at least s(t−1)+t(s−1) marks on st representatives, but no representative can carry two. This is impossible whenever st>s+t. The smallest bipartite rectangle is **K_(2,3)**: seven required marks on six representatives. No global blocker budget, optimization, or diagonal selection is involved.

## All residual contact charts contain the forbidden rectangle

Use the unfiltered local ledger and the structural reductions in the [109 support atlas](https://github.com/eliottcassidy2000/math/blob/00be15a58767e864f19325a73fdbd63c9aa0846f/research/erdos151_no_touch_109_bipartite_support_atlas_20261214.md). The local bounds u≤31 and D≤11 follow from the incidence inequalities established in the [65-edge ledger](https://github.com/eliottcassidy2000/math/blob/3d08c86417e11e966c7e455a5b5bacdf5e97a357/research/erdos151_no_touch_sixty_five_total_free_edges_forced_outside_charges_20261214.md), before using any total cap. **Delete the test on h+j entirely**, rather than increase its threshold. The replay gives exactly the same 43 rows (in fact h+j≤75 already on every local ledger row), so the atlas's shape arguments apply with no global cap. Apply also the [ordinary-outsider exchanges](https://github.com/eliottcassidy2000/math/blob/961a2fca5d161a490af28da454bd0bad2bf3e15b/research/erdos151_no_touch_seventy_eight_weighted_cycle_blockers_20261214.md) at nine simple mates and b=28, at eight usable/eight simple mates and b=29, and the arm-list exclusion at seven usable mates and b=29. These are structural exclusions, not global edge-budget comparisons.

* **Nine usable parents:** the charged-support chart is K_(4,5) or K_(4,5) minus one edge. As in the atlas, when seven are simple use only the 20 charged supports (the possible uncharged support between the two nonsimple parents is unnecessary). Delete at most two nonsimple parents. The remaining sides include a K_(2,5), K_(3,4), or K_(4,3), with at most one missing edge. Each contains K_(2,3).
* **Eight usable parents:** their chart is K_(4,4) minus at most one edge, or K_(3,5). Delete at most one nonsimple parent. The remaining sides include K_(3,4) minus at most one edge or K_(2,5). Each contains the rectangle.
* **Seven usable parents:** all seven are simple. After the b=29 arm exclusion the charged chart is K_(3,4) minus at most one edge, which contains the rectangle.

This uses the same data as the 123-edge proof without paying for the blockers individually: giving each representative a left/right state exposes a local conflict. The reusable dictionary is the [spoke-state atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-link-extension/true-twin-spoke-states.md) plus [joint witness pricing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-link-extension/open-wedges-fill-square-price-slack.md). The earlier session's random draws were cochromatic involution/doubling, sparse harmonic observers, and Chan–Pak tagged inverses; this final contradiction uses exact witness labels rather than analogy.

## Unfiltered ledger replay

```js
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

if(rows.length!==43)throw Error("row count");
for(const {u,e,D,w,b,t,h,A,j} of rows){
 const F=b-A-t;
 if(w===9&&A===9){
   if(F>20)continue;
   if(b===28){if(h!==47||t!==0)throw Error("ordinary");continue;}
   if(F!==19&&F!==20)throw Error("nine-mate shape");
 }else if(w===8&&A===9){
   if(F>20)continue;
   if(F!==20)throw Error("eight-mate shape");
 }else if(w===7&&A===9){
   if(u!==30||e!==5||D!==9||t!==0||j!==20||b<29||b>30)throw Error("seven / nine");

 }else if(w===7&&A===7){
   if(u!==30||e!==5||D!==9||t!==0||b<29||b>30||h!==(b===29?51:53))throw Error("seven / seven");
 }else if(A===8){
   if(w===7){
     if(u!==30||e!==5||D!==9||t!==0||b<29||b>30||h!==(b===29?50:52))throw Error("seven / eight");
   }else if(w===8){
     if(u!==30||e!==5||F<21||F>22||b<29||b>30||
       (b===29?(h!==50||D!==9||t!==0):(h<(F===21?51:52))))throw Error("eight / eight");
   }else throw Error("eight usable");
 }else throw Error("unexpected");
}

const shapes=[[2,5,1],[3,4,1],[3,5,1],[4,4,1],[4,5,1],[2,5,0],[3,4,0]];
for(const [a,b,cut] of shapes){
 const E=Array.from({length:a*b},(_,e)=>[Math.floor(e/b),e%b]);
 for(let i=-1;i<(cut?E.length:0);i++){
  const M=Array.from({length:a},()=>new Uint8Array(b));
  E.forEach(([u,v],j)=>{if(j!==i)M[u][v]=1});
  let ok=false;
  for(let u=0;u<a;u++)for(let v=u+1;v<a;v++)if(M[u].reduce((s,x,j)=>s+x*M[v][j],0)>=3)ok=true;
  if(!ok)throw Error("missing K23");
 }
}

console.log({rows:rows.length,maxLedgerCharge:Math.max(...rows.map(x=>x.h+x.j))});
```
