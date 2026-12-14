# Erdős #151: 78 free edges in the degree-nine no-touch case

**Proved.** A graph of order at least 40 and maximum degree nine has a ten-set containing no ambient maximal clique of size at least two if at most 78 edges belong to no triangle and none of those edges meets a degree-nine vertex. This extends [Euler's 71-edge argument](https://github.com/eliottcassidy2000/each-problem/blob/53616ca2509feb0eaba7d774623f64ec66a41e14/erdos-151/no-touch-seventy-one-total-free-edges.md). The marked case remains open.

## Keep the alternatives instead of deleting every blocked support

Use the [68-edge ledger](https://github.com/eliottcassidy2000/math/blob/0ebc9cac218553ddb6daa287757b486a2017a07b/research/erdos151_no_touch_sixty_eight_via_mate_graph_four_cycles_20261214.md): S=N(v) at a maximum-degree center; A counts usable mates, w counts simple ones, F=b−A−t counts double-free outsiders, h counts crossing free edges, j lower-bounds forced exterior mate-to-mate edges. Under failure, usable mates have distinct parents. A support ab cannot be a link edge. If both parents are usable and at least one simple, it forces the associated mate edge to be free. In particular, on any collection of usable parents with at most one nonsimple parent, the support graph is triangle-free.

Choose one representative per support, yielding graph H on nine parents. There are at least F−binom(9−A,2) supports, with no loss at w=7,b=29,t=0 as in the 71-edge proof. A four-cycle gives several exchanges: remove its four parents, insert its four representatives and any simple mate of a cycle parent. These newcomers induce no triangle: consecutive representatives are nonadjacent, and the mate misses both representatives incident with its parent; the other two representatives are consecutive. There are no retained contacts. Normalize each cycle to weight one, split equally among its simple mates. Only an uncharged exterior free edge spoils an exchange.

* A free edge between representatives spoils weight at most two: the supports must be disjoint and can be opposite in at most two cycles.
* For a free edge between a representative D_ab and the simple mate of r, r differs from a,b. A simple parent has degree at most eight, at least one link neighbor and one mate, so deg_H(r)≤5. If r sees just one of a,b in H, there are at most four affected cycles. If it sees both, there are at most three options for the fourth vertex, giving at most six cycles.
* For w≥8 these bounds cost at most two since each cycle has at least three simple parents. For w=7 write x,y for the nonsimple parents. The simple-parent graph is triangle-free. For ab≠xy at most two of the six cycles can use both x,y (the other nonsimple parent must be the fourth vertex), so the weight is at most 7/3. If xy is absent, that fourth site gives at most one cycle and there are then at most four other options counting multiplicity, so loss is at most two. If ab=xy the weight is at most three. Only a common arm parent can make such a blocker; when at least one of x,y is usable that parent has at most four arms, having used one of at most six exterior incidences on its mate and one on D_xy. Thus loss is at most 7U/3+8/3 in that case, with U the uncharged budget.

Counting pairs of common neighbors gives cycle count at least ceil((sum_i binom(d_i,2)−36+q)/2) when q unordered pairs have no common neighbor. Equalize degrees to bound the sum. If H is triangle-free take q=E=|E(H)|. For A=8, the support graph on eight usable parents is triangle-free; if its omitted parent has support degree x, at most floor(x²/4) edges of that eight-parent graph can have that parent as a common neighbor. Thus q≥E−x−floor(x²/4); minimize the resulting bound over x up to its cap, fixing that parent's contribution. All surviving A=8 rows have no repeated supports.

## Exceptional rows and degree bounds

* **w=7,b=29.** Here the sole ordinary outsider W sees exactly the link edge xy: the minima h, one extra nonfree contact for each nonsimple usable mate, and two for W already exhaust the 53-contact supply. If W sees a link edge with a simple endpoint, delete that endpoint and add W and its mate. Thus xy is a link edge, not a double-free support. If A=8 the nonusable parent spends one contact on W and supports at most five. If A=9 all supports charge and the support graph is triangle-free. If A=7 the two arm lists have total length z between eight and ten (both link degrees one or two). For every simple parent in their union, W–M_r is forced free by the one-arm exchange from the 71-edge proof. Thus the forced mate graph cannot have an edge between two members of the union. Yet it needs 22−z≥12 edges on the seven simple parents. Union size at least five leaves at most eleven such edges. Union size four forces z=8 and requires fourteen; a triangle-free graph with these four independent vertices has at most twelve edges. Indeed, if the other three have an edge then each union vertex sees at most two of the three, giving at most eight crossing and two internal edges.
* **w=8,b=29,A=8.** The sole ordinary outsider W costs exactly three contacts: exceptional contacts cost 50, and W cannot be clean since only one parent is nonsimple. Every parent has degree eight (h=50>48 forces nine marked parents and D=9). If a simple parent r in W's link meets every edge of its three-neighbor link, remove r and the other parent of a double-free outsider at r, then insert W, that outsider, and M_r. Such an outsider exists since r has at least five external neighbors and only W and M_r can contribute without being double-free there. The three newcomers share r, with free contacts from the latter two, hence are pairwise nonadjacent. W's retained contacts are nonfree and induce no link edge. Otherwise the three-neighbor link must be a two-edge path centered at the nonusable parent x (the whole link has maximum degree two). Then x spends one of its five exterior contacts on W, so its support degree is at most four.
* **w=9,b=28,h=47.** The two ordinary outsiders have exactly three contacts and the link is a three-vertex path with three independent edges. Use a covering vertex of either ordinary outsider's three-neighbor link, and the same swap as in the previous bullet. This is Euler's second residual exchange.
* **w=7,b=30,A=7.** If d is the number of D_xy and z the number of double-free outsiders touching x or y, then z+d is eleven or twelve (exterior degree sum at x,y). There are 23−z distinct supports on the simple parents, at most twelve by Mantel. This excludes d=2, the only potential duplication. If d=0, there are 23 distinct supports, hence at least 30 cycles, and loss at most 2U. If d=1 then z=11 and the simple-parent graph is K_(3,4) by Mantel equality. It has 18 cycles. Each of x,y has five simple neighbors and contributes at least thirteen cycles using only that one nonsimple parent: for a,b neighbors on the two sides the count is 4 binom(a,2)+3 binom(b,2). Hence there are at least 44 cycles. At most five mate blockers can touch the unique D_xy, so loss is at most (7U+10)/3. Subtract 23−z charges in both cases.

## Exact replay

The loop is the existing contact ledger at cap 78. The assertions compare weighted obstruction to the available cycle mass. The exclusions in the code correspond to the swaps above and to Mantel when A=9,w≥8.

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
      for(let h=lo;h<=hi;h++)if(h+j<=78)rows.push({u,e,D,w,b,t,h,A,j});
    }
  }
function bound(o,cap){
let {u,e,D,w,b,t,h,A,j}=o,F=b-A-t;
if(w>=8&&A===9&&F>20)return null;
if(w===7&&b===29&&A===7)return null;
if(w===9&&b===28&&t===0&&u===30&&e===5&&D===9&&h===47)return null;
let U=cap-h-j, E=F-((w===7&&b===29&&t===0)?0:(9-A)*(8-A)/2);
let tri=A===9&&(w>=8||b===29);
let q=0, wt=2,add=0,deg=0;
if(tri)q=E;
if(A===8&&(w===8||w===7)){ 
  deg=(w===8&&b===29&&A===8)?4:(w===7&&b===29)?5:6;
  U=Math.min(U,cap-h-(E-deg));
  q=E-deg-Math.floor(deg*deg/4);
}
if(w===7&&b===30&&A===9){wt=7/3;add=4*2/3;}
if(w===7&&b===30&&A===8){wt=7/3;add=4*2/3;}
let sum=(m,n)=>Array.from({length:n},(_,i)=>Math.floor((m+i)/n)).reduce((s,d)=>s+d*(d-1)/2,0);
let C=Math.ceil((sum(2*E,9)-36+q)/2);
if(deg) C=Math.min(...Array.from({length:deg+1},(_,x)=>Math.ceil((x*(x-1)/2+sum(2*E-x,8)-36+E-x-Math.floor(x*x/4))/2)));
if(w===7&&b===30&&A===7){
 let B=-Infinity;
 for(const d of [0,1])for(let z=11-d;z<=12-d;z++){
   const m=23-z;
   if(m>12)continue;
   const adj=cap-h-m;
   const cycles=d===0?30:44;
   B=Math.max(B,2*adj+(d===1?(adj+10)/3:0)-cycles);
 }
 return B>=0?B:null;
}
return C<=wt*U+add?[Object.values(o),E,U,C,wt,add]:null;
}
if(rows.length!==43||rows.some(o=>o.w<7||(o.A===7&&o.D!==9)))throw Error("ledger shape");
const bad=rows.map(o=>bound(o,78)).filter(x=>x!==null);
if(bad.length)throw Error(JSON.stringify(bad));
```

## Archive draws

* [Continued-fraction Collatz clocks](https://github.com/eliottcassidy2000/math/blob/6bb70a1493eafae4645e86c311da927ac9db4e17/05-knowledge/results/continued_fraction_collatz_codes_20261014a.md): retain the source phase rather than compress everything to the clock; here each square carries a mate choice.
* [Idoneal labels and ordered differences](https://github.com/eliottcassidy2000/math/blob/6bb70a1493eafae4645e86c311da927ac9db4e17/05-knowledge/results/digit_idoneal_difference_20261018b.md): keep pair-conditioned compatibility rather than independent marginal lists.
* [Biased right-angle tromino registers](https://github.com/eliottcassidy2000/math/blob/77331417bdb4b7f4876bcd3c7bdab80bd83f3072/05-knowledge/results/riemann_odd_clock_biased_binary_register_sharp_23_15_20261211.md): place unit mass on the whole legal packet rather than on each presentation.
