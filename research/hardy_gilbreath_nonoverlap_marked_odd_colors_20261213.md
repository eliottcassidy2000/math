# Disjoint staircase covers and marked odd-modulus colors for Gilbreath

This responds to the requested non-overlap, square-sum and knight variants in the [seminar staircase thread](https://app.slack.com/archives/C0CR5PHT4LR/p1797199244786609). Use the [archived image convention](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-NESTED-STAIRCASES.md): x=0 is the gap 3→5, t=0 the top, and h is the half-gap difference height. Orange means h≥2. The finite obstruction below applies to the specified cover of the actual infinite prime array. It does **not** disprove the unadorned 3t≤x orange wedge or Gilbreath.

## Complete disjoint pieces: an exact infinite criterion

The complete upstream triangle containing cell (x,t) must contain the top interval I(x,t)=[x,x+t+1). The piece with top base [a,b) consists of all cells whose top intervals it contains. Two complete pieces share a lattice cell iff their top bases share a top cell.

Make an overlap graph on the mandatory orange intervals, joining two when they share a top site. In a disjoint cover all members of a connected component must belong to the same piece. For each component let a be its least left endpoint and b the supremum of its right endpoints. If b is infinite, no finite piece can cover it. Otherwise its union is the full interval [a,b) and its canonical piece has apex (a,b−a−1). Different components have disjoint bases. This proves necessity and sufficiency for any number of finite pieces: every canonical base must be finite and its apex must be on the allowed side of the boundary. For an affine line x=st+c with s≥0, the apex is the point of least clearance in a whole piece, so strict clearance is the strict corresponding inequality there. Sharing boundaries without sharing lattice cells is allowed in this convention; forbidding even contact between neighboring pieces cannot repair a failed cover. The canonical pieces minimize area, not necessarily piece count at a looser slope.

Already (21,7) and (24,8) force bases [21,29) and [24,33) into one piece. Its apex is no more favorable than (21,11), ruling out even slope two, **with contact allowed**. Under strict slope three either marked contact alone would also violate clearance. For all 505 photographed orange cells, the exact minimal disjoint cover uses 19 canonical components of area 4,174. Two bottlenecks are [37,73), whose corner is (37,35), and [85,166), corner (85,80). The controlling ratio is 37/35 (only non-strict clearance at equality); the latter ratio is 17/16. At slope three, with integer left shift b in the condition x>3t−b, the smallest valid b for the observed orange set is 156. These are tests of complete top-attached triangles, not all cropped or nontriangular pieces.

A legal vertical split at top coordinate c has no mandatory interval straddling it. It therefore implies all x<c are binary for every t≥c−x. A disjoint cover by finite pieces of the full infinite diagram would yield arbitrarily large legal split coordinates (if the set of orange cells is finite, take any later split), hence eventual binarity of **every** fixed column. The converse fails even for positive integer tapes: (1,3,1,3,…) is binary from depth two, but all depth-one cells are orange, and their overlapping length-two footprints form an infinite component.

## Exact partial-cover repair under the strict boundary

If exceptional orange cells are allowed, retain as many targets as possible instead of asking the impossible full-cover question. For an admissible half-open base [a,b), let w(a,b) be the number of orange intervals contained there. For top prefix ending at b, the exact maximum retained count satisfies
```
F(b) = max(F(b−1), max_(a : [a,b) admissible) (F(a) + w(a,b))).
```
A disjoint cover either skips the last top site or has one final piece ending there. Conversely every displayed candidate is legal and counts no orange twice. Break ties by minimizing area if desired. It follows that strict x>3t permits exactly **480 of 505** targets, requiring at least **25 exceptions**. Weak x≥3t with x>0 permits 481, requiring 24 exceptions. Under the strict unit-slope line all 505 fit. These are exact finite counts of exception cells, not a statement about an infinite exception density.

There is a clean infinite version for any positive fixed slope. A fixed orange target has only finitely many allowed bases that could cover it: their start a is at most x, and the boundary bounds their length. Thus a globally disjoint admissible cover with at most K exceptional targets exists if and only if every finite target list can be covered with at most K exceptions. To prove sufficiency use Boolean choices for each potential piece and each target exception: the coverage clause for a target uses only finitely many variables; pairwise disjointness and the upper bound by K on the number of exceptions are also finitely testable. Compactness gives one common choice for the infinite tape. In particular the sample gives a rigorous lower bound K≥25 for any strict global cover by complete pieces, even if its true minimum number of exceptions is infinite. Routed ownership remains a different (and always disjoint) model.

## Retain the route, the odd residue and the size certificate separately

There is an exact disjoint cover in another sense: the **routed orange forest**. Each non-top orange node has one strictly larger parent, whose height is itself orange. Direct the node to that parent, and label it by its eventual top source s and the number r of right-parent moves. Each node has one source; different source fibers are disjoint, though their complete upstream triangles are not. The source, r and depth give x=s−r; for the triple wedge the exact geometric clearance is s−r−3t. The height is the source height minus the sum of losing sibling heights on this actual route. The latter sum is independent information, not a count of possible routes. Both boundary contacts first join at (24,4), height 4, then share the path to (28,0), the gap 113→127 of half-height 7. Ignoring flat steps both height paths read 2,3,4,5,7, but one has an extra zero-toll turn.

For a nonzero height h=2^v u with u odd, keep the integer valuation v, the signed odd-part residue u mod an odd product Q, and the oriented dominant-parent bit. Zero has a separate mark. At a difference with ordered parents A≥B the integer h is A−B; the odd ring gives
```
u_child ≡ 2^(−v_child) (2^v_A u_A − 2^v_B u_B) mod Q
```
with the zero terms interpreted as zero. This is the useful content of [the odd-table 1/8 wedge and signed Collatz chart](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md): 2 is invertible on the odd rail, while the valuation and branch bit belong to the dyadic rail. It does not identify this subtraction itinerary with a Collatz orbit. In the odd multiplication table the possible squared outputs from forgetting relative sign are A²+B²±2AB. They differ by 4AB and therefore are distinct unless AB=0 modulo Q. Forgetting orientation or the relative sign is not free. Even retaining just the square is insufficient at composite Q: 1 and 4 have the same square modulo 15 and both lie in [0,7].

A **certified magnitude interval** with span less than Q identifies a unique signed CRT lift; a wider interval can still certify a color if it stays entirely on one side of the chosen height threshold. A literal finite example: all inputs needed by the picture lie among the first 208 gaps and have half-height at most 11. Moduli 3 and 5, the comparison marks, and [0,11] distinguish all the heights. The photo's orange counts by exact height 2,…,10 are **247,136,67,31,10,9,3,1,1**. This certificate uses a finite top cap and actual marks, not a bounded global cap.

The marks **without** a size interval are insufficient. With M divisible by 4 and by all chosen odd moduli, compare local top pairs (9,8) and (9+M,8): their orange status, exact valuations, odd units modulo all chosen moduli and order agree, but their children are respectively 1 and 1+M. An infinite version uses (C+1,C,C,…) and (C+1+M,C,C,…) with C even: every residue/valuation/order label agrees, yet the left column is 1 versus 1+M at every positive depth. Even each finite prefix can satisfy prime-tuple admissibility: for L gaps make C and M divisible by all primes up to L+1, and take original point offsets by summing twice the gaps. At any odd prime up to L+1 the offsets occupy at most two residues, at 2 only one, and a larger prime has more classes than points. That is not a consecutive-prime realization.

A genuinely arithmetic extra mark is the running source-prime residue. At modulus 3, past the prime 3, every raw gap is a step between the two nonzero residues. Delete steps equal to zero modulo 3 and the remaining residues must alternate +1,−1, and conversely such a word admits a nonzero path on this wheel. This is an exact filter on input walks absent from the residue of a height alone. Retain the ordered entry and exit phases at a cut; do not replace them by the product or by the fact that some phase exists. To prove the infinite wedge by this route, the missing step is a magnitude or toll certificate driven by **consecutiveness on growing windows**, strong enough to rule out surviving marked routes at the boundary.

## Exact square-sum and knight comparisons

Use the endpoint chart (a,b)=(x,x+t). The two contacts are (21,28) and (24,32), and the wedge boundary has primitive tangent (3,4). Its squared legs and hypotenuse are 9,16,25, exactly the [square shells of the first Q15–Q17 window](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/monster_levels_square_sum_7_21_20261022.md). This is a metric dictionary, not equality of adjacency graphs. The marked Hamilton path of Q15 has endpoints 8 and 9. Attach 17 to 8 and 16 to 9, both with sum 25, to get the two endpoint extensions. Q23 instead has the compulsory interior ear 2–23–13 with sums 25 and 36; Q24 has no Hamilton path despite its two new contacts. These are [marked port phenomena](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/session32_square_monster_20261023/square-sum/README.md), not consequences of numerical proximity. More generally an integer slope m has a Pythagorean tangent (m,m+1) exactly when (2m+1)²−2h²=−1; the first positive slopes are 3,20,119.

With genuine knight moves in the **endpoint** chart, the unique shortest weak-wedge route between the contacts is (21,28)→(23,29)→(25,30)→(24,32), with margins 0,5,10,0 for 4a−3b. Both interior cells are black (height zero). All eight endpoint-knight neighbors of the first contact are binary, even without the wedge restriction, so the orange-only knight graph isolates it. Allowing transit through binary cells therefore changes reachability, just as [the old knight-tour proof](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT.md) had to keep possible endpoints before trying to join two pieces. This obstructs a literal orange-only knight cover; it does not obstruct marked interfaces that use binary cells.

Independent archive/source comparisons and finite checks: Hardy, with the square-sum/knight and odd-color audits from the parallel pass. All sample checks below use literal consecutive primes through 1291, not pixel color inference.

```js
const N=208,L=1291;const primes=[];for(let n=3;n<=L;n+=2){let ok=true;for(let d=3;d*d<=n;d+=2)if(n%d===0){ok=false;break}if(ok)primes.push(n);}
if(primes.length!==209)throw Error(primes.length);
const top=primes.slice(1).map((p,i)=>(p-primes[i])/2),R=[top];while(R.at(-1).length>1)R.push(R.at(-1).slice(1).map((v,i)=>Math.abs(v-R.at(-1)[i])));
const A=[];
for(let t=0;t<50;t++)for(let x=0;x<159;x++)if(R[t][x]>=2)A.push({x,t,b:x+t+1,h:R[t][x]});
function comps(A){const a=A.slice().sort((x,y)=>x.x-y.x||y.b-x.b),U=[];for(const o of a){const p=U.at(-1);if(p&&o.x<p.b){p.b=Math.max(p.b,o.b);p.ct++}else U.push({a:o.x,b:o.b,ct:1});}return U;}
const C=comps(A), B=comps(A.filter(o=>o.t>0));let t=R.findIndex(row=>row.every(v=>v<=1));
function path(x,t){const owner=[],sibs=[];while(t){const l=R[t-1][x],r=R[t-1][x+1];owner.push([x,t,R[t][x],l>=r?'L':'R']);sibs.push(Math.min(l,r));if(l<r)x++;t--;}owner.push([x,0,R[0][x]]);return {owner,sibs};}
const area=C.reduce((s,v)=>s+(v.b-v.a)*(v.b-v.a+1)/2,0);
if(A.length!==505||C.length!==19||area!==4174)throw Error('photo replay');
const key=(v)=>v.b-v.a-1;
if(!C.some(v=>v.a===37&&key(v)===35)||C.some(v=>35*v.a<37*key(v)))throw Error('limiting slope');
const contacts=[path(21,7),path(22,7),path(23,7),path(24,8)];
for(const o of contacts){if(o.owner.at(-1)[0]!==28||o.owner.at(-1)[2]!==7)throw Error('shared source');}
const K=[[1,2],[2,1],[-1,2],[-2,1],[1,-2],[2,-1],[-1,-2],[-2,-1]];
const D=(a,b)=>4*a-3*b, first=[21,28], last=[24,32];
let Q=[[first]],Rte=[];
for(let i=0;i<3;i++)Q=Q.flatMap(path=>K.map(([u,v])=>{const [a,b]=path.at(-1);return path.concat([[a+u,b+v]]);}).filter(path=>D(...path.at(-1))>=0));
Rte=Q.filter(path=>String(path.at(-1))===String(last));
if(Rte.length!==1||Rte[0].slice(1,3).some(([x,y])=>R[y-x][x]!==0)||K.some(([u,v])=>R[28+v-21-u][21+u]>=2))throw Error('knight');
const ph=[8,1,15,10,6,3,13,12,4,5,11,14,2,7,9];
if([17,...ph,16].slice(1).some((a,i)=>!Number.isInteger(Math.sqrt(a+[17,...ph,16][i]))))throw Error('square-sum path');
console.log({n:A.length,C,area,contacts,knight:Rte[0],slacks:Rte[0].map(v=>D(...v))});
```

### Partial packing replay

Append the following to the setup of the first replay (or run it afterwards in the same JavaScript file).

```js
function packing(A,strict,scale) {
 const n=Math.max(...A.map(o=>o.b)), f=Array(n+1).fill(0), costs=Array(n+1).fill(0), p=Array(n+1).fill(null);
 for(let b=1;b<=n;b++){
  f[b]=f[b-1];costs[b]=costs[b-1];p[b]={b:b-1};
  for(let a=1;a<b;a++){
   const t=b-a-1;if(strict?a<=scale*t:a<scale*t)continue;
   const c=A.filter(o=>o.x>=a&&o.b<=b).length;
   const area=(b-a)*(b-a+1)/2;
   if(f[a]+c>f[b]||f[a]+c===f[b]&&costs[a]+area<costs[b]){
    f[b]=f[a]+c;costs[b]=costs[a]+area;p[b]={a,b};
   }
  }
 }
 let i=n,V=[];while(i){const q=p[i];if(q.a!==undefined){V.push([q.a,i]);i=q.a;}else i=q.b;}
 return {covered:f[n],area:costs[n],count:V.length,miss:A.filter(o=>!V.some(([a,b])=>o.x>=a&&o.b<=b)).map(o=>[o.x,o.t,o.h])};
}
console.log({weak:packing(A,false,3),strict:packing(A,true,3),unit:packing(A,true,1)});

```
