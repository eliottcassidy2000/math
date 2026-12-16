# Staggered interval defects read the Gilbreath wall by a graph cut

Let `a = (a₀,…,aₙ)` have nonnegative integer entries, with `a₀` odd and every later entry even. This is the parity profile of every positive-depth absolute-difference row starting with the primes `2,3,5,…`; taking another absolute difference preserves the profile. For a measured interval `i<j`, report only the residue modulo four of
```
D(i,j) = 2 sum_{k=i}^j a_k − sum_{k=i}^{j−1} |a_{k+1}−a_k|.
```
No separate endpoint values need to be reported. Make the measurement graph on sites, with one undirected edge per reported interval (repeated independent reports count as parallel edges). Let λ be the minimum number of report edges crossing a cut separating sites 0 and 1, zero if they are disconnected.

**Theorem.** With at most e wrong residues and s erasures, every such row's next wall residue `|a₁−a₀| mod 4` is recoverable exactly when λ > 2e+s. The necessity holds even if the entire row is promised to have height at most three. Under a cap of three on just the next wall cell, this decides whether it is 1 or 3.

## Proof

Write `D(i,j) = a_i + a_j + 2Σ min(a_k,a_{k+1})` (sum from k=i through j−1). Every interior overlap is even except possibly the first, for which the parity is `c = [a₀<a₁]`. Define binary site potentials
```
b_0 = (a_0−1)/2 + c (mod 2),
b_i = a_i/2 (mod 2) for i>0.
```
After subtracting 1 from a report touching 0 (and 0 otherwise) and dividing by 2, the report is `b_i+b_j` modulo two. This divides a known even residue; it is not division by a unit mod 4. Reports of unexpected parity can be treated as known erasures at a cost of at most one erased edge per such error. Also
```
(|a_1−a_0|−1)/2 = b_0+b_1 (mod 2).
```
Indeed `|a₁−a₀| = a₀+a₁−2 min(a₀,a₁)` and this minimum has parity c. In the clean case the desired bit is the XOR of reports on *any* 0–1 path. This permits disjoint or overlapping physical intervals: it is their **endpoints** that must meet. After s erasures there are at least λ−s edge-disjoint paths by the edge form of max-flow/min-cut. At most e path values are wrong, so strict majority suffices. Equivalently, report vectors for opposite target values differ on a separating cut and have distance at least λ.

For sharpness, fix a minimum cut with 0 on the flipped side and 1 off it. One row is `(1,0,…,0)`. In the second row use `a₀=3`, `a₁=0`, and `a_i=2` at precisely the other sites on the flipped side (zero elsewhere). Then `c=0` in both rows. Their binary site potentials differ exactly on the flipped side, their wall flags differ, and their reports disagree exactly on the cut. If λ≤2e+s, erase up to s of those edges and split the remaining differing reports into two sets of sizes at most e. The same corrupted record then fits both rows. In particular no other statistics of the actual **reported residues** defeat the obstruction.

## Infinite strip and old run atlas

If the only allowed interval lengths on the half-line are a nonempty set `L ⊂ {1,2,…}`, with every translate allowed, clean recovery is possible from finitely many reports iff the gcd of L is 1. Necessity follows from endpoint classes. For sufficiency, take a finite Bézout combination for 1; walk the positive steps first and then the negative ones, keeping every endpoint nonnegative. With exactly two coprime lengths r,s, the shortest report chain has length `min_{ru+sv=1} (|u|+|v|)`, since any chain supplies a signed combination and the construction realizes each combination. Consecutive lengths m,m+1 give the two-report chain `0 → m+1 ← 1`.

On an even binary-height tail `a_i∈{0,2}`, the *unreduced* overlap sum divided by two is the number of adjacent one-pairs, i.e. the number of ones minus the number of maximal one-runs. This is the literal run statistic in the [July figurate atlas](https://github.com/eliottcassidy2000/math/blob/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79/04-computation/figurate_two_axes_macmini_S109.py), which counts subsets by number of maximal runs. Reducing the compensated interval defect modulo four kills those bulk run counts and preserves the corrected odd boundary mark. This differs from the [previous raw-interval obstruction](https://github.com/eliottcassidy2000/math/blob/b652a45fc7ce70f27dfb53b4ab8de3d7722c2a10/research/nemenyi_gilbreath_248_gap_collar_slide_and_one_bit_descendant_strip.md): here a report already couples two consecutive rows. It is not a free read of the prime input and does not give the cap at the true prime wall.

Related alternatives: the [quadratic loss budget](https://github.com/eliottcassidy2000/math/blob/3ba4809ce5172b1131454d316e1ebc690ba74830/research/gilbreath-staggered-quadratic-overlap-wall-certificate.md) reads exact failure across depths for a supplied tape. The [Pascal-weighted overlap read](https://github.com/eliottcassidy2000/math/blob/83beb6dcc041ff2f088ce0fa5eee04684172bf65/research/gilbreath-staggered-overlap-minimal-interval-pooling.md) reads one comparison bit per depth along with the known seed. Neither result replaces the missing endpoint heights in the compensated-interval model; the endpoint cut is the exact replacement in that model.

## Replay

Exhaust all 64 measurement graphs on four sites and all 16 rows with `a₀ ∈ {1,3}` and the other heights in `{0,2}`. The 3,072 opposite-flag comparisons recover the cut values exactly; 16, 30, 16, 2 graphs have values 0, 1, 2, 3, respectively.

```js
const E = [[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const A = [1,3].flatMap(x=>Array.from({length:8},(_,s)=>
  [x,...[0,1,2].map(i=>2*((s>>i)&1))]));
const B = A.map(a=>E.map(([i,j])=>{
  let d = 0;
  for (let k=i;k<=j;k++) d+=2*a[k];
  for (let k=i;k<j;k++) d-=Math.abs(a[k+1]-a[k]);
  return ((d-Number(i===0))>>1)&1;
}));
const F = A.map(a=>(Math.abs(a[0]-a[1])-1)/2);
const count = [0,0,0,0];
for(let g=0;g<64;g++){
  const wt=b=>b.reduce((s,x,k)=>s+x*((g>>k)&1),0);
  let d=7, cut=7;
  for(let i=0;i<16;i++) for(let j=i+1;j<16;j++)
    if(F[i]!==F[j]) d=Math.min(d,wt(B[i].map((x,k)=>x^B[j][k])));
  for(let v=1;v<16;v+=4)
    cut=Math.min(cut,wt(E.map(([i,j])=>((v>>i)^(v>>j))&1)));
  if(d!==cut) throw Error('cut mismatch');
  count[cut]++;
}
console.log(count);
```
