# Staggered Gilbreath loss pools: the endpoint graph and its exact fault budget

**Exact finite readout theorem.** This reconstructs a named fold output or a quadratic wall-certificate summand from interval reports. It does not give the arithmetic estimate on consecutive primes needed by Gilbreath.

## A two-shore graph, for any site function

Let (a_0,…,a_n) be a nonnegative integer row. Write (d_i=|a_{i+1}-a_i|). For an integer-valued site function (f), retain the single loss report
```
D_f(l,r) = 2 sum_{i=l}^r f(a_i) - sum_{i=l}^{r-1} f(d_i),   l<r.
```
Take a cumulative potential (P_0=0), (P_{i+1}-P_i=f(a_i)+f(a_{i+1})-f(d_i)). Then
```
D_f(l,r) = L_l + R_r,   L_l = f(a_l) - P_l,   R_r = f(a_r) + P_r.
```
Hence **left and right occurrences of an index are different vertices**. Make an edge between left (l) and right (r) for every queried interval. Along any path from left 0 to left 1, take the alternating sum beginning with plus. It is (L_0-L_1=2f(a_0)-f(d_0)), irrespective of intermediate offsets or row length. In particular
```
D_f(0,5) - D_f(2,5) + D_f(2,6) - D_f(1,6) = 2 f(a_0) - f(d_0).
```
No common ending index between reports starting at 0 and 1 is required. The zero tests and the telescoping across times in the [quadratic half-gap certificate](https://github.com/eliottcassidy2000/math/blob/3ba4809ce5172b1131454d316e1ebc690ba74830/research/gilbreath-staggered-quadratic-overlap-wall-certificate.md) still work when each same-row subtraction is supplied by such an alternating path. For (f(x)=x) and (a_0=1), the wall survives exactly when the alternating sum is 1; the whole next wall height is 2 minus that sum.

## Exact error budget of the graph read

In the unrestricted integer-potential model, the minimum Hamming distance between two report vectors with distinct left contrast is the minimum edge cut `c` separating left 0 and left 1. To see this, replace right potentials by their negatives so edge values are differences. If the contrast changes, edges with changed reports separate the two distinguished vertices: a path of unchanged edges would force their potential changes to agree. Conversely shifting the potential by one on one shore of a minimum cut changes precisely those cut reports and changes the contrast. Thus (2e+s<c) is the exact condition for (e) arbitrary wrong edge reports and (s) marked erasures. For sufficiency, [edge Menger](https://www.cs.cornell.edu/courses/cs6820/2021fa/handouts/flows.pdf#page=12) gives (c) edge-disjoint paths; discard paths touching erasures, then take a strict majority of the signed sums. For necessity, erase up to (s) cut edges and split the remaining differences between the two permitted error sets. The guarantee applies to actual physical reports; the general cut lower bound itself is for unrestricted potentials.

For the linear report, the usual design with (k) distinct common right ends (r≥ 2) has **exact physical distance (k)** even for the yes/no wall test on odd-wall/even-tail rows. Take (a=(1,2,0,…,0)) and (a'=(1,4,0,…,0)). The reports starting at 0 agree, and the (k) reports starting at 1 each differ by 2. The next wall heights are 1 and 3. The (k) disjoint two-edge paths give the matching lower bound on distance. This does not assert these two rows occur for consecutive primes.

## A fault threshold for weighted or modular prefix pooling

This extends to endpoint-corrected minimum reports, which are differences of their two prefix potentials. For a target weighted sum of potentials, take the weights in the same ring as the reports (integers or Z/q), with total weight zero. Then replace the separating cut above by **the smallest cut whose shore has nonzero total target weight**. The proof works without a field: in a difference of two fitted charts, each connected component of unchanged reports has constant potential change. A change in the target implies at least one such component has nonzero total weight, and its entire boundary has changed reports. Conversely adding the unit 1 to one shore changes exactly its boundary and changes the target by the shore weight. This gives the exact distance for the unrestricted register model, including the one-edge targets in the [two-row wall test](https://github.com/eliottcassidy2000/abstract-structures/blob/6e677684097bc83254d0d88e7e0f83ce50bc61ac/abstract-concepts/gilbreath-two-row-overlap-decode-and-staggered-prefix-gluing.md) and the modular weighted targets in the [Pascal prefix-pool construction](https://github.com/eliottcassidy2000/math/blob/10631edaa662950c48602951731663908c69ad2b/research/gilbreath-optimal-contiguous-pools-for-pascal-overlap.md). For the two-row threshold, design the banks independently: robustly recovering both named minima is sufficient, but not claimed optimal for just their joint yes/no verdict.

## Sharp noiseless linear criterion on physical rows

If (f(x)=x), (a_0=1) and the tail ranges over all nonnegative even integers, the graph connectivity criterion is necessary as well as sufficient **for an exact affine-linear decoder of the height**. To prove necessity, the nonconstant functions (a_i) for (i≥ 1) and (m_i=min(a_i,a_{i+1})) for (0≤ i<n) are linearly independent modulo constants. To isolate (m_i), (i≥ 1), use a mixed finite difference varying (a_i,a_{i+1}) separately between 0 and 2. Once these coefficients vanish, varying (a_1) through 0, 2, 4 separates (m_0=min(1,a_1)) from (a_1); independent variations separate the other coordinates. Since (P_i=2∑_{j<i}m_j), the formal potential variables (L_1,…,L_{n-1},R_1,…,R_n) are independent modulo constants: for internal indices, (L_i+R_i=2a_i), (R_i-L_i=2P_i), while (R_n) has the only (a_n) term. The only pinned variable is (L_0=1). A component shift on the component of left 1 when it does not contain left 0 therefore obstructs any affine-linear identity, by independence. This last argument does **not** prove a nonlinear lower bound for arbitrary physical banks.

## Even named outer endpoints and total mass do not repair overlap-only data

The following two increasing lists consist entirely of primes and begin (2,3,5,7,11), but each skips later primes. Four absolute-difference rounds give
```
(2,3,5,7,11,13,19,29,31,37)  -> (1,2,2,2,4,0)
(2,3,5,7,11,23,31,37,41,43)  -> (1,4,2,2,2,0)
```
The rows have the same **named** outside endpoints, mass 11, overlap vector ((1,2,2,2,0)), and full-row variation 7. The next wall heights are nevertheless 1 versus 3. This strengthens the obstruction for **one overlap layer plus ordered outer endpoints**, not the separate [all-depth reflection obstruction](https://github.com/eliottcassidy2000/math/blob/11d11d4faff67ab893faa240136588091eea6a35/research/ramanujan_gilbreath_two_width_overlaps_and_oriented_wall.md) with unordered endpoints. Neither is a counterexample to Gilbreath. This also complements rather than replaces [the Pascal-weighted query result](https://github.com/eliottcassidy2000/math/blob/83beb6dcc041ff2f088ce0fa5eee04684172bf65/research/gilbreath-staggered-overlap-minimal-interval-pooling.md): that work queries overlap sums and can recover only an apex residue from its parity simplification; here the input is a bank of endpoint-bearing losses and the read is an exact local contrast.

## Archive ledger

- The [Gewirtz packet row-sum test](https://github.com/eliottcassidy2000/math/commit/741722e2d9ffd484217b42ccf36f024f3c76c8da) motivated retaining the two named projections instead of assigning a whole packet one mass. A Gilbreath overlap window does not inherit constant row sums; the exact replacement is the pair of potentials (L,R).
- [Golay pants gluing](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/golay23_89_torsion_pants_minimal_gluing_erdos_20261212.md) cancels an intermediate marked term in two gluing routes. The alternating-path rule is the additive boundary analogue; no Golay group law is imported.
- The [repunit prime-column rail](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/prime_quartet_27_41_marked_1009_repunit_20261208.md) distinguishes compatible residue addresses from the actual integer. Alternating decoding works modulo each chosen modulus, but recovering height from CRT still requires a height bound. Modulo 4 alone does not distinguish heights 1 and 5.
- The [Gordian partition lift](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/01-canon/theorems/THM-2330-partition-lattice-gordian-lift-spectrum.md) motivated comparing one forgotten compartment with its full named refinement. Here one can price the missing interface exactly: the minimum cut of the endpoint graph. No statement about knot distances follows.

## Replay

```js
const step=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const sum=a=>a.reduce((s,x)=>s+x,0);
const loss=(a,l,r,f)=>2*sum(a.slice(l,r+1).map(f))-sum(step(a.slice(l,r+1)).map(f));
let trials=0;
for(let v=0;v<5**6;v++){
  let y=v,a=[1];
  for(let i=0;i<6;i++){a.push(2*(y%5)); y=Math.floor(y/5);}
  for(const f of [x=>x,x=>x*(x-1)]){
    const d=loss(a,0,5,f)-loss(a,2,5,f)+loss(a,2,6,f)-loss(a,1,6,f);
    if(d!==2*f(a[0])-f(step(a)[0])) throw Error(JSON.stringify(a));
    trials++;
  }
}
if(trials!==31250) throw Error(trials);
const seeds=[[2,3,5,7,11,13,19,29,31,37],[2,3,5,7,11,23,31,37,41,43]];
const rows=seeds.map(p=>step(step(step(step(p)))));
const read=a=>[a[0],a.at(-1),sum(a),sum(step(a)),a.slice(1).map((x,i)=>Math.min(x,a[i]))];
if(JSON.stringify(read(rows[0]))!==JSON.stringify(read(rows[1])) ||
   rows.map(a=>step(a)[0]).join()!=='1,3') throw Error('fixture');
```
