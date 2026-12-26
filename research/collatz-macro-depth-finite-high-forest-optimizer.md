# Exact finite periodic depth density for arbitrary color-dependent macro clocks

2026-12-26. This closes the *finite optimization* left between the [minimal-guard block packing](https://github.com/eliottcassidy2000/each-problem/commit/7f5f7627be84ebe9cf494cd29f66ccebf5d0fef3) and the [large-guard limit](https://github.com/eliottcassidy2000/each-problem/commit/73e8c09c9d3122cb97bb5d6e262fda914d10023a). It is an exact finite algorithm, not a closed elementary formula or a polynomial-time algorithm. It optimizes over all macro trees, not a prescribed tree. The [all-periodic root theorem](https://github.com/eliottcassidy2000/math/commit/cde5742e9a849fad6cf2a98d43e6f491ca4bdf37) and [full high-root fiber lemma](https://github.com/eliottcassidy2000/math/commit/d091f267c59aff7beaeca9949cae37b72b610034) are the only structural dependencies. No synchronization estimate or ordinary Collatz conjecture assumption.

Let M=2^a m, m odd divisible by3. For each target d≥1 find the maximum density of colors of macro depth ≥d among all periodic colorings of period dividing M, with arbitrary positive finite color-dependent clocks. All 3-units are root. The optimizer separates over doubling orbits O on the multiples of3 mod m; use phases p mod ℓ=|O|, literal halving p→p−1. Normalize a chosen root phase to0.

## 1. The exact finite state of the high lane

Enumerate forests on phases: each phase p is either root or has a parent P(p)≠p; following parents always reaches a root. For each nonroot phase define its high-lane depth h_p as distance to root. Give its edge the least positive physical halving duration r_p=(p−P(p)) mod ℓ (between1 and ℓ−1). If the parent is root the clock may also be reduced to this duration.

Define c_p as the sum of edge durations along the path from p to its last transient ancestor (the edge from depth one to root is NOT included). Reject any forest with c_p>a. This is necessary because the high dyadic class n≡0 mod2^a contains positive representatives of exact valuation a, and each nonroot landing must occur before the first odd step. It remains sufficient after the threshold construction below.

For each nonroot phase p put

    w_p = a − max{ total duration on a forest path from a nonroot phase q to p }.

The zero-length path q=p is included. Equivalently initialize w=a and process vertices in decreasing h, updating w_parent=min(w_parent,w_p−r_p) for nonroot parents. The feasibility c_q≤a gives w_p≥c_p≥0.

**Interpretation.** Every actual periodic coloring with this high-lane forest and specified clocks is forced to give the SAME color as its high lane to every input at phase p whose valuation ≥w_p. Indeed if the high class at child q has valuation≥w_q and a nonroot parent reached after r_q halvings, then *all* valuations ≥w_q−r_q at the parent are forced to have that parent color: lift a desired positive target y by 2^r_q, with its named odd phase. Iterate this implication from every high lane. The root high phases are root across all valuation fibers.

## 2. Exact low-lane dynamic program

For valuations v=0,...,a (v=a denotes the high class, all valuations≥a), define depths D(p,v) in increasing v:

* If p is a root phase, D(p,v)=0.
* At nonroot phase p, if v≥w_p, D(p,v)=h_p.
* Otherwise
    D(p,v)=1+max( {0} union {D(p−t mod ℓ,v−t):1≤t≤v}).

The last line enumerates every possible nonroot next landing before the first odd step. A zero value from the max can be attained by waiting exactly v+1 physical steps, forcing an odd step into the units. If a positive target is chosen, give this low state the corresponding physical clock t. All references are to smaller valuations. For each root phase assign B; for each high group (p,v≥w_p) assign one distinct color with clock r_p and parent color at P(p) (B if root); for every lower exact valuation assign a separate color with the maximizing clock. This is an actual period-M coloring: high parents satisfy w_parent≤w_p−r_p when nonroot, so their color is independent of actual starting valuation, while a depth-one high color reaches root either all-even or after an odd step. Low states have a known exact valuation. Root clock lcm of orbit lengths preserves all root phases under all-even, and any odd step stays in units. Thus every enumerated feasible forest yields the displayed D exactly, with a unique root and finite depths.

## 3. Why this finite search is complete even with unbounded clocks and merged colors

In an arbitrary chart, the high phase p has some color c; choose arbitrarily high representatives so its macro path is entirely even. Its high successor is the literal phase P(p)=p−r(c) mod ℓ. This is a forest since color depths strictly decrease until the root. Distinct phases can have the same color, but splitting them for a new constructed chart only makes the optimization more permissive and is legal. Nonroot parent can't equal p (then the high color wouldn't change). The entire transient-to-transient cost c_p using actual r(c) is ≤a, as above. Reduce each duration to the least positive representative of its residue difference. Depths are unchanged, costs decrease, and every threshold w_p weakly increases because the longest incoming path cost decreases. Thus the constructed chart forces fewer low valuations into a particular high group, not more.

For a fixed original chart, compare its actual depth with D for the reduced forest. At root phases the actual color is root everywhere. At valuations ≥the new w_p, the original was already forced to be the high color, so depth is equal. At a lower v, any original depth≥2 must land at a nonroot color after some actual duration 1≤t≤v (otherwise the first odd step would have entered root). The dynamic rule considers that same t, and induction in v proves D≥original depth. Depth≤1 is automatically dominated in a nonroot phase. This proves pointwise domination and completeness, not merely a lower construction.

Now for each forest sum the integer mass

    B_(a,d)(ℓ;forest)= Σ_{p=0}^{ℓ−1} Σ_{v=0}^{a} W_v 1{D(p,v)≥d},
    W_v=2^(a−v−1) for v<a, W_a=1.

Take maximum B_(a,d)(ℓ) over feasible forests with phase0 root (rotation symmetry). Then the exact global maximal density is

    [1/(2^a m)] Σ_O B_(a,d)(|O|).

The root set, forest and low-state optimization can vary independently on different odd orbits; use their common root clock lcm. There are at most ℓ^(ℓ−1) parent maps with root phase0 fixed, each checked/optimized in polynomial time in ℓ and a. If m has multiple orbits of the same length, optimize that length just once.

## 4. Example: modulus 9, exact formula at every guard

Nonunit odd orbits have sizes1 and2. The length-two orbit has one root phase and at most one high nonroot phase; its high color must have depth1, with w=a. All lower valuations on the nonroot phase can jump by two even steps back to that phase, reducing valuation by two each time. Its optimal depth is 1+floor(v/2) for exact v<a; the high class has depth1. Therefore for m=9

    D_(a,1)(9)=1/9,
    D_(a,d)(9)= (1/9) max(0, 2^(−2(d−1))−2^(−a))   (d≥2).

For instance depth two is impossible at a=2 even though the large-guard limit is 1/36. It first appears with a=3 and density1/72. This exposes a real finite-high-lane deficit, not simply the raw divisible-by-2 tail.

## 5. Exact replay and finite data

The following exhaustive search checked lengths ℓ=2,...,7, guards a=0,...,6 and all targets d≤a+1 at once. At a=6, the maximal numerator vectors B for d=1,...,7 are:
* ℓ2: 64,15,3,0,0,0,0
* ℓ3: 128,46,14,4,0,0,0
* ℓ4: 192,77,29,9,2,0,0
* ℓ5: 256,108,44,16,4,0,0
* ℓ6: 320,139,59,23,7,0,0
* ℓ7: 384,170,74,30,10,2,0.

The optimizer reproduces B_(a,1)=(ℓ−1)2^a and B_(a,a+1)=floor((ℓ−1)/(a+1)) at every tested pair (the latter is the known minimal-guard packing). No inference of a closed formula from this table is claimed.

```js
for(let l=2;l<=7;l++)for(let a=0;a<=6;a++){
 let best=Array(a+2).fill(0),P=Array(l).fill(-1);
 function run(){
  let dep=Array(l).fill(-1),cost=Array(l).fill(0),w=Array(l).fill(a);
  for(let p=0;p<l;p++)if(P[p]<0)dep[p]=0;
  function dfs(p,seen){
   if(dep[p]>=0)return true;
   if(seen>>p&1)return false;
   let j=P[p];if(!dfs(j,seen|1<<p))return false;
   dep[p]=dep[j]+1;cost[p]=dep[j]?((p-j+l)%l)+cost[j]:0;
   return cost[p]<=a
  }
  for(let p=0;p<l;p++)if(!dfs(p,0))return;
  for(let p=0;p<l;p++)if(cost[p]>a)return;
  let ord=Array.from({length:l},(_,i)=>i).sort((i,j)=>dep[j]-dep[i]);
  for(let p of ord)if(P[p]>=0&&dep[P[p]]>0)
   w[P[p]]=Math.min(w[P[p]],w[p]-(p-P[p]+l)%l);
  for(let p=0;p<l;p++)if(w[p]<cost[p])throw Error("threshold");
  let D=Array.from({length:a+1},()=>Array(l).fill(0)),hist=Array(a+2).fill(0);
  for(let v=0;v<=a;v++)for(let p=0;p<l;p++){
   let d=0;
   if(dep[p]){if(v>=w[p])d=dep[p];else{
     d=1;for(let t=1;t<=v;t++)d=Math.max(d,1+D[v-t][(p-t%l+l)%l])
   }}
   D[v][p]=d;hist[d]+=v===a?1:2**(a-v-1)
  }
  let sum=0;for(let d=a+1;d>=1;d--){sum+=hist[d];best[d]=Math.max(best[d],sum)}
 }
 function rec(p){
  if(p===l){run();return}
  P[p]=-1;rec(p+1);
  for(let j=0;j<l;j++)if(j!==p){P[p]=j;rec(p+1)}
 }
 rec(1);
 if(best[a+1]!==Math.floor((l-1)/(a+1)))throw Error("minimal guard");
 if(best[1]!==(l-1)*2**a)throw Error("mass");
 console.log(l,a,best.slice(1))
}
```

Archive connections: [hierarchical clocks](https://github.com/eliottcassidy2000/math/commit/1d62da1b7ab4d1355c263879d5a31ee4a9da69ee) retain physical duration, [shared-address precision](https://github.com/eliottcassidy2000/math/commit/8d68667e00ee81d2897442dd692e81fe409846ac) retains a full address rather than independent coordinates, and [physical pair-clock no finite quotient](https://github.com/eliottcassidy2000/math/commit/efc4edd7f5cd04225245fb3fe9608650141f8fc2) warns that the actual synchronization lattice is a different infinite-state object. The key new state variable is w_p, the forced merged valuation threshold; neither h_p nor the unordered orbit size alone determines the finite chart.