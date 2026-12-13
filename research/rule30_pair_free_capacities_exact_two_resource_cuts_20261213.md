# Closed-form availability penalties for pair-free Rule 30 banks

The [cyclic register optimizer](https://github.com/eliottcassidy2000/abstract-structures/blob/08fce45bde49b59a48f7407c8465071f239a4288/concepts/cross-fold-seams/rule30-pair-free-all-size-optimization.md) handles arbitrary availability by a finite search. Two natural constrained banks admit exact formulas without a search over totals. [Hardy's independent note](https://github.com/eliottcassidy2000/math/commit/885e8e67129cd16222c34cd6a6275cc8e02f19d9) derives the integral cycle cover and complementary layers; here we add the closed capacity formula and the mixed-sign result for alternate registers. Use its eight-register pure-phase, pair-free model: each register can use at most one of its spatial parities. Let d_i be its signed count, N=Σ|d_i|, and D=Σd_i. Separation h≥1 holds iff
```
|−D+2(d_i+d_(i−1))| ≤ N−2h  for every i modulo 8.
```
The indices and parity marks are essential; one cannot substitute an unlabelled four-vertex class for an XOR response.

## Uniform spatial parity: the exact penalty is one deficit

Suppose every available physical cell has the same spatial parity; after reversing the common sign write x_i=d_i≥0, with capacity a_i. Since D=N the lower bound on an adjacent pair is x_i+x_(i−1)≥h and the upper bound is x_i+x_(i−1)≤N−h. The latter follows from the former: the six other registers split into three disjoint adjacent pairs. Hence feasibility is exactly a_i+a_(i−1)≥h everywhere.

Write E=min a_i over even **register indices**, and O=min a_i over odd register indices. Whenever feasible,
```
N_min = 4h + max(0,h−E−O).
```
The common spatial parity here is not register parity. The size can reach 5h: capacities h·(1,1,0,1,1,0,1,0) force and attain it.

**Proof by complementary levels.** Counts above h may be clipped to h. Expand a feasible count vector into h binary vertex covers of the eight-cycle of register adjacencies. At level t∈{1,…,h}, include an even register if x_i≥t and an odd one if x_i≥h+1−t. An adjacent pair cannot omit both, since that would have sum≤h−1. Conversely summing any h such covers, constrained by the corresponding availability masks, gives a feasible count vector without exceeding any capacity: a register can appear only in its own a_i allowed levels. Thus the unweighted minimum splits exactly over levels, even if optimal cover shapes are not nested. Every level is feasible by the adjacent capacity test.

At a particular level the least available vertex cover is 4 if and only if one of the two alternating classes is fully available. Otherwise its minimum is 5. To see the upper bound 5, take an inclusion-minimal cover inside the available set (which itself covers). Its complement is an independent dominating set on the eight-cycle: each cover vertex must neighbor the complement or it would be redundant. Each complement vertex dominates at most three vertices, hence there are at least three in the complement. The only size-four covers are the two alternating classes, by equality in the adjacent constraints at h=1. The even class is available at levels t≤E; the odd class at levels t≥h+1−O. Their union has min(h,E+O) levels. All remaining levels cost one extra, proving the formula. Sorting the eight capacity breakpoints is enough to construct the count vectors in compressed form.

For nonnegative individual cell prices the exact weighted version is a minimum-cost **b-edge cover**: regard each adjacent constraint as a vertex of an eight-cycle, and each selectable cell in register i as one unit-capacity edge joining the two constraint vertices it meets. Each vertex must receive at least h selected incidences. The constraint matrix is the unoriented incidence matrix of a bipartite multigraph, hence totally unimodular; adding upper bounds preserves it. The LP therefore gives a physical integral optimum and works without enumerating N or D. An exact separable weighted algorithm prices an even register at level t by its t-th cheapest physical cell and an odd register by its (h+1−t)-th cheapest, forbidding unavailable choices. Sum the independent minimum weighted covers at all levels. An optimal count vector gives those physical costs under complementary decomposition, so the sum is a lower bound. Conversely these prices denote distinct actual cells at each register across levels; selecting the independent minima gives a feasible bank at exactly that price.

## Only alternate registers available: either spatial sign is allowed

Now just the four even-indexed registers may supply cells, but each can have either or both **available** spatial signs, from which a pair-free selection uses only one sign. The adjacent-sum inequalities reduce to one per active register. Put P=Σ d_i over positive d_i and Q=Σ(−d_i) over negative d_i. The condition becomes
```
h ≤ P−d_i   and   h ≤ Q+d_i   for each of the four registers.
```
If all selected cells have the same sign, this forces each of the four counts to be at least h. If both signs occur, either sign needs at least two registers: with just one positive, P−d_i=0 at that register; the negative case is symmetric. Therefore the only mixed sign patterns have two registers of each sign, and the inequalities again require every magnitude to be at least h. The converse holds for each such pattern.

So there are exactly eight candidate sign patterns (all plus, all minus, or two plus). If none supports h cells on each register, **no larger bank can rescue feasibility**. Otherwise the cardinality is exactly 4h, and with nonnegative cell prices the optimum is the cheapest of those eight patterns using the h cheapest cells of the chosen sign at each register. This proves that dropping the common-spatial-parity hypothesis in Euler's example still cannot save a cell when the offered registers are alternating. Finite non-alternating availability behaves differently, as the 5h example above shows.

This is an exact capacity and cost result in the archived pure-phase separation model, not a recovery claim for arbitrary Rule 30 traces.

## Replay

Compare the single-spatial-parity formula with direct integer enumeration for all capacities 0,1,2 across eight registers and all h=1,…,4. An independent integer-dual check prices each subset of edges as h times its size minus the capacities of vertices where two selected edges meet; it gives the same minimum.

```js
function dual(a,h){
 let val=0;
 for(let m=0;m<256;m++){
  let v=0;
  for(let i=0;i<8;i++){
   const x=(m>>i)&1,y=(m>>((i+7)%8))&1;
   v+=h*x-a[i]*x*y;
  }
  val=Math.max(val,v);
 }
 return val;
}
function direct(a){
 const best=[0,Infinity,Infinity,Infinity,Infinity],x=[];
 function go(i,s,m){
  if(i===8){m=Math.min(m,x[0]+x[7]);for(let j=1;j<=m;j++)best[j]=Math.min(best[j],s);return;}
  for(let v=0;v<=a[i];v++){x[i]=v;go(i+1,s+v,i?Math.min(m,x[i-1]+v):m);}
 }
 go(0,0,4);return best;
}
let checked=0,extra=null;
for(let t=0;t<3**8;t++){
 let m=t,a=[];
 for(let i=0;i<8;i++){a.push(m%3);m=Math.floor(m/3);}
 const v=direct(a);
 for(let h=1;h<=4;h++){
  const w=a.every((x,i)=>x+a[(i+1)%8]>=h)?dual(a,h):Infinity;
  const e0=Math.min(...a.filter((_,i)=>!(i&1))),o0=Math.min(...a.filter((_,i)=>i&1)); if(w<Infinity&&w!==4*h+Math.max(0,h-e0-o0))throw Error([a,h,w,e0,o0]); if(w!==v[h])throw Error([a,h,w,v[h]]);
  if(w<Infinity&&w>4*h&&!extra)extra={a,h,w};
  checked++;
 }
}
console.log({checked,extra});
```
