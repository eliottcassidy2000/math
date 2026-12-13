# Optimal cut-history reads: bounded block seams and the exact blue rate

Fix a Hamilton spine on n vertices. Each off-spine chord independently carries a fair bit; for a cut k, record the shortest span of each bit among its crossing chords, or infinity if absent. This ordered pair is exactly the two endpoint cut-birth history of the marked complement line. A query reads one raw chord bit; an algorithm must be exact on every input of its stated model. Let A(n) be the minimum expected number of queries. Let B(n), K(n) be the analogous optima when the input is known to be blue (reflection-fixed) or black (not reflection-fixed). Blue is uniform over reflection orbits. We use raw chord queries, not interval-parity queries. The [span factorization of Littlewood](https://github.com/eliottcassidy2000/math/blob/3a99c1d8d536a23efae8b8d930c2bdf9252aefe1/research/littlewood_tournament_cut_history_query_optimum_span_factorization_20261213.md) gives a different finite approximation for the unconstrained optimum. Here the whole decision tree can be split spatially, even without span factorization, and that determines the *optimal* blue constant, not only the cost of a reflected fixed policy.

## 1. Gluing two complete histories costs only O(1) expected queries

For a separator between consecutive blocks of sizes n and m, a span-s chord is a pair of vertices of difference s. At most s such chords cross the separator. Up to span s−1, every cut in a spine of length at least s+1 has at least s−2 crossing chords: one of each span 2,…,s−1. Thus the chance it does not yet have both bits is at most min(1,2^(3−s)) in the independent model. The bound remains available for a *decision* to query at span s: requiring a cut still unsettled after seeing some span-s chords is a subset of the event that it was unsettled at the beginning.

Solve the two blocks first. Scan crossing chords in increasing span. At each span use the block histories to add any new internal births of that span. Query a crossing chord only if it touches a cut still missing at least one birth. Induction on span proves exactness, including the separator cut, which has no internal births. A chord spanning s crosses s cuts, so the expected additional cost is bounded by
```
sum_(s≥2) s min(1,s*2^(3−s)) = 107/4.
```
Therefore A(n+m)≤A(n)+A(m)+107/4.

## 2. Ungluing costs only O(1), even from an arbitrary global policy

An internal cut at distance d from the separator cannot be touched by a crossing chord of span ≤d. Its local births through span d are therefore known from the global history without further queries. Start from a global optimal tree and reconstruct the separate block histories. In each block scan in increasing span, using the global births for spans through d at each cut, and querying a chord only if it touches a cut with d<s and at least one local birth still missing. When using a queried chord at span s, only update the cuts with d<s; all other births of span s are already supplied by the global output. This is exact for each block by induction on span.

On each side there are at most s−1 internal span-s chords that can touch a cut with d<s, since their near-separator endpoint must lie in the last or first s−1 positions, respectively. Each tests at most s−1 such cuts. The local unsettled probability obeys the same bound min(1,2^(3−s)) whenever there are local chords of span s. Read no bit twice. The total extra expected cost is bounded by
```
2 sum_(s≥2) (s−1) min(1,(s−1)*2^(3−s)) = 39.
```
Every algorithm returning both local histories needs at least A(n)+A(m) expected queries *inside the blocks*: for one block, fix all outside bits as free constants, and count only queries to the independent inside input. This gives an exact decision tree for that block for each outside assignment. Sum the two inequalities. Hence A(n+m)≥A(n)+A(m)−39.

Divide the two bounds after splitting a long spine into blocks of size L and one remainder. The limsup and liminf differ by at most (39+107/4)/L for every L, hence coincide at c. In particular
```
 (A(L)−39)/L ≤ c ≤ (A(L)+107/4)/L.
```
This is a finite-block approximation of the unrestricted adaptive optimum, not a bound on the efficiency of enumerating the finite trees.

## 3. Knowing blue halves the optimal rate, not just a particular scan

Split a blue board into the left half, a central singleton if n is odd, and the right half. The right internal board is the reflection of the left, and every orbit inside a given half is independent. No orbit of a remaining chord shares a bit with the internal board. Solve the left half and reflect its output. Scan the remaining chords as in the gluing construction above. There are at most two separators and thus at most 2s remaining chords per span. Each bank of at least s−2 shorter chords uses at least ceil((s−2)/2) independent orbit bits; even a bank meeting the center cannot place more than two chords in one orbit. Replace the probability term in the gluing series by min(1,2^(1−ceil((s−2)/2))); the series is still finite, uniformly in n. Thus B(n)≤A(floor(n/2))+O(1).

Conversely start from any exact blue decision tree and recover the left internal history by ungluing along the separator adjacent to it. Additional left reads cost at most the one-sided version of the ungluing series, since left bits alone are independent. In counting effective reads of left bits, a read of a reflected right chord counts as reading that very same bit, and repeated reads count at most once. Fixing the independent outside orbits makes the combined algorithm into an exact reader of the uniform left half. Therefore B(n)≥A(floor(n/2))−O(1).

To compare black and unrestricted, let p be the probability of being blue before conditioning. There are Θ(n²) two-element reflection orbits, each with a fair independent agreement test, so p is exponentially small in n². From an unconditional optimal reader, K(n)≤A(n)/(1−p). In the other direction, test for blue before reading the history by comparing reflected pairs until a disagreement; the expected number of queries is less than four. On a black input run the black-optimal reader, reusing any queries, and on the rare blue input read the entire board. This gives A(n)≤4+(1−p)K(n)+p binom(n−1,2), so K(n)=A(n)+O(1). Consequently the optimal leading rates for known blue and known black are **c/2 and c**, respectively, even for unrestricted adaptive readers.

The same leading rates apply if the outer chord is pinned to fix a canonical representative of an unordered complement line. Complement swaps the two output histories and bijects the two pin values in each color. Knowing the pin value for free can therefore lower the optimum by at most one query. Without a pin the calculation refers to a uniformly marked end.

## 4. Optional span truncation has a faster bulk error

If the target reports births only up to span S, larger spans carry independent bits and are irrelevant to that target. Applying the same gluing and ungluing with the loop stopped at S gives a limiting optimal rate c_S. Of the cuts at span s, those at distance at least s−1 from either spine end have exactly s(s−1)/2−1 shorter crossing chords. For all but O(s) span-s chords, every cut it touches is of this type. Continuing a truncated reader with the increasing-span scan thus costs at most
```
n sum_(s>S) min(1,s*2^(2−s(s−1)/2)) + O(1)
```
in expectation. The exceptional end chords cost O(1) in total, bounded by a universal constant times sum_s s min(1,s*2^(3−s)). Thus c_S increases to c with a Gaussian-in-S tail bound, and each c_S can alternatively be approximated by the finite-block estimate above. There is no restriction on the order of the queries used by a truncated optimal solver.

## Small exact replay of the gluing and ungluing algorithms

Enumerate all boards and all separators through order 6. This checks reconstruction, not the asymptotic optimality assertions, which follow from the exact decision-tree comparisons above.

```js
function replay(n){
 const E=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)E.push([i,j]);
 const inf=n, fresh=()=>Array.from({length:n-1},()=>[inf,inf]);
 const update=(H,i,j,b,ok)=>{for(let k=i+1;k<=j;k++)if(ok(k))H[k-1][b]=Math.min(H[k-1][b],j-i);};
 const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
 const spans=Array.from({length:n},(_,s)=>E.map(([i,j],h)=>[i,j,h]).filter(([i,j])=>j-i===s));
 for(let mid=1;mid<n;mid++)for(let x=0;x<1<<E.length;x++){
  const isCross=(i,j)=>i<mid&&j>=mid;
  const full=fresh(),locals=fresh(),joined=fresh(),split=fresh();
  for(const [h,[i,j]] of E.entries()){
   update(full,i,j,x>>h&1,()=>true);
   if(!isCross(i,j))update(locals,i,j,x>>h&1,()=>true);
  }
  for(let s=2;s<n;s++){
   for(let k=1;k<n;k++)for(let b=0;b<2;b++) {
    if(locals[k-1][b]===s)joined[k-1][b]=Math.min(joined[k-1][b],s);
    if(k!==mid&&s<=Math.abs(k-mid)&&full[k-1][b]===s)split[k-1][b]=s;
   }
   for(const [i,j,h] of spans[s]){
    const needs=(H,k)=>H[k-1].some(u=>u===inf);
    if(isCross(i,j)&&Array.from({length:s},(_,r)=>i+1+r).some(k=>needs(joined,k)))
      update(joined,i,j,x>>h&1,()=>true);
    if(!isCross(i,j)&&Array.from({length:s},(_,r)=>i+1+r).some(k=>s>Math.abs(k-mid)&&needs(split,k)))
      update(split,i,j,x>>h&1,k=>s>Math.abs(k-mid));
   }
  }
  if(!same(full,joined)||!same(locals,split))throw Error([n,mid,x]);
 }
 return n;
}
console.log([3,4,5,6].map(replay));
```
