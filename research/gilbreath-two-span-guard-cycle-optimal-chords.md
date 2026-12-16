# Sharp fixed repair of the two-span Gilbreath guard clock

**Exact on the realizable synthetic wall model.** Retain Erdős's staggered reports of differences between half-guard masses at two depths, with the two known initial guard values at 0 and 1. The source of the [guard-cut theorem](https://github.com/eliottcassidy2000/math/blob/2ece28bc213292156aae0238d55f09177ac0190c/research/gilbreath-one-guard-staggered-depth-cuts.md) realizes an arbitrary non-root cut by assigning guard 5 on one shore and 1 outside; thus cut distance is exact even for these physical synthetic tapes. It is not a prime-side estimate.

## The critical cycle

Take coprime report spans a<b and depths 0 through a+b−1. Keep every report of span a or b. Put n=a+b. The cyclic step +a modulo n is either an ordinary forward step +a or a wrap step −b, so the entire graph is one n-cycle. It has exactly two anchor-to-anchor arcs, of edge lengths t and n−t, where t is the inverse of a modulo n in {1,…,n−1}. At this horizon a single erasure is harmless, but one adversarial substitution is not.

This is also the first nontrivial horizon robust to one erasure with just the two spans. At every shorter horizon the report graph is an induced proper subgraph of that cycle, hence a disjoint union of paths. If a component has no anchor, it is unreadable. Otherwise, to protect all unknown depths against one erasure, each nontrivial path would need both anchors as its endpoints, hence there could be only one nontrivial path. An unknown vertex of degree at most one always exists before the critical cycle:

**Endpoint check.** Let H be the largest depth, 2≤H≤n−2. If H<b, and a>1, the unknown H lies in a span-a path; either it is isolated or it has only one incident report, since its only possible backward edge has span a. If H<b and a=1, H has degree one. For b≤H≤n−2 (which implies a≥2), the depth H−b+1 lies between 1 and a−1, so its only possible edge has span a. If that depth is 1, use either depth 2 when a≥3 (same obstruction) or b−1 when a=2: it has the single backward edge of span 2, since H=b at this exceptional case. Thus an unanchored vertex always has degree ≤1.

## Exact number of additional fixed, distinct reports

At the critical cycle, allow new reports on **any distinct depth pair** (not just a or b); no repeats and no new depths. Write m=n−2 for the number of unknown guards.

- If both arcs contain an unknown vertex, exactly **ceil(m/2)** new reports are necessary and sufficient to correct one wrong report.
- If the anchors are consecutive around the cycle, the number is **floor(m/2)+1** for m≥2.
- For a=1,b=2 the graph is already complete on three depths and the single unknown has degree 2; there is no such repair by distinct reports on the existing depths.

Indeed after contracting the two anchors, the dangerous cuts of original size 2 are **exactly nonempty consecutive runs of interior vertices on one arc**. A cut involving both arcs already crosses at least four edges. Thus the repair must hit each singleton, proving ceil(m/2). If there is only one nonempty arc, it must also hit the cut of *all* unknowns, so at least one new edge must touch an anchor. Counting incidences on the unknowns then gives ceil((m+1)/2).

For the matching construction, order the interior lists on the two arcs. Regard an interior vertex as an escape if it receives a new edge to the other arc or an anchor.
1. For two odd-length lists use a single cross-arc edge, one escape in each list.
2. For two positive even-length lists use two cross-arc edges with distinct endpoints in each list.
3. For mixed lengths use one cross-arc edge and one more escape on the even-length list, connected to an anchor not already adjacent to that vertex.
4. If just one list is nonempty, give it one escape if odd and two if even, each connected to a nonadjacent anchor. Such an anchor exists for every chosen vertex whenever m≥2.

Take the middle vertex for one escape; for two escapes in a list of length≥4 take its first and a strictly interior vertex (both vertices if its length is 2). After removing escapes, each residual list has even size 2h; pair its first h vertices to its last h in order. This introduces no old cycle edge: for h≥2 the endpoints are at least two positions apart, and for h=1 a deleted escape separates them. The only nonempty interval in such a residual order closed under the pairings is the whole residual list. In fact its first index j must be ≤h, so it contains j+h, and hence h+1; pairing h+1 to 1 forces j=1 and then includes every pair. A run containing the whole residual list contains an escape, unless it contains no residual vertices at all; in that case a nonempty run consists of escapes. Thus every dangerous cut has a new crossing report.

By the guard-cut theorem, distance three is exactly what corrects one substitution for the full integer wall, not just for an unrestricted register model. This also protects against two marked erasures. The degree lower bounds concern augmentation of a **given** two-span bank, not globally optimal unconstrained depth reports, as studied in the [arbitrary-depth-pair budgets](https://github.com/eliottcassidy2000/math/blob/9f68fed3400382e2f3a1854e1a5bd33798a7e947/research/ramanujan_gilbreath_distinct_staggered_depth_fault_budget.md).

For spans **27 and 127**, the two arc lengths are 97 and 57 because 27·97≡1 mod 154. There are 152 unknown depths and **76** additional distinct reports are necessary and sufficient. This uses the same spans as the [palindromic overlap experiment](https://github.com/eliottcassidy2000/math/blob/e1506dd325c520ede9d12f18705f45ed9af438c2/research/gilbreath-two-width-palindromic-prefix-cutoff-27-127.md), but it protects the full guard clock, not palindromic charges.

## Archive ledger

- [Transitive tournament Chebyshev–Pell companions](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/01-canon/theorems/THM-1880-the-a-b-functional-frame-chebyshev-pell-companions.md) retain a cyclic root-of-unity address behind an ordered polynomial read. Here the cyclic address is an exact permutation of depth labels; the marked arc lengths, not merely the period, specify the repair.
- [Simplicial up-Laplacian](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/01-canon/theorems/THM-224-simplicial-up-laplacian.md) distinguishes relations among reads from the potential differences in their kernel. Here the first cycle relation detects one inconsistent report but does not itself correct it; each two-edge cut has to be hit.
- [Projective Frobenius defects](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/05-knowledge/results/cauchy_tournament_dictionary_projective_frobenius_defect_20261211.md) keep the named lift of an edge orbit. Here a chord is indexed in cyclic order but then is transported back to a specific pair of physical depths. No arithmetic transport of Frobenius is asserted.

## Exact repair replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function gear(a,b){
 const n=a+b, order=Array.from({length:n},(_,i)=>i*a%n), at=order.indexOf(1);
 const P=order.slice(1,at), Q=order.slice(at+1).reverse();
 const used=new Set(), added=[], key=(x,y)=>Math.min(x,y)+','+Math.max(x,y);
 for(let i=0;i<n;i++)used.add(key(order[i],order[(i+1)%n]));
 function add(x,y){const k=key(x,y);if(x===y||used.has(k))throw Error('repeat '+[a,b,x,y]);used.add(k);added.push([x,y]);}
 const paired=(T,E)=>{const v=T.filter((_,i)=>!E.includes(i)),h=v.length/2;if(h%1)throw Error('parity');for(let i=0;i<h;i++)add(v[i],v[i+h]);};
 const one=T=>Math.floor(T.length/2), two=T=>T.length===2?[0,1]:[0,Math.floor(T.length/2)];
 const root=x=>add(x,used.has(key(x,0))?1:0);
 let m=n-2;
 if(!P.length||!Q.length){
   const T=P.length?P:Q;if(T.length===1)return {impossible:true};
   const E=m%2?[one(T)]:two(T); for(const i of E)root(T[i]);paired(T,E);
 }else if(P.length%2&&Q.length%2){
   const i=one(P),j=one(Q);add(P[i],Q[j]);paired(P,[i]);paired(Q,[j]);
 }else if(!(P.length%2)&&!(Q.length%2)){
   const I=two(P),J=two(Q);for(let t=0;t<2;t++)add(P[I[t]],Q[J[t]]);paired(P,I);paired(Q,J);
 }else{
   const [O,E]=P.length%2?[P,Q]:[Q,P],i=one(O),J=two(E);
   add(O[i],E[J[0]]);root(E[J[1]]);paired(O,[i]);paired(E,J);
 }
 for(const A of [P,Q])for(let i=0;i<A.length;i++)for(let j=i;j<A.length;j++){
   const C=new Set(A.slice(i,j+1));if(!added.some(([x,y])=>C.has(x)!==C.has(y)))throw Error('bad cut '+[a,b,i,j]);
 }
 if(added.length!==Math.ceil(m/2)+Number(Math.min(P.length,Q.length)===0&&m%2===0))throw Error('count');
 return {P,Q,added};
}
let count=0;
for(let a=1;a<=36;a++)for(let b=a+1;b<=64;b++)if(gcd(a,b)===1){gear(a,b);count++;}
console.log(count);
console.log(JSON.stringify(gear(27,127)));
```
