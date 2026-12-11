# Hadamard holes give the sharp first variation for two almost-cliques

2026-12-11. **PROVED, in the two-part, vertexwise defect model at density 3/8.** Let (G) have at least (3n^2/8) edges. Suppose its vertices can be partitioned into two parts, with each vertex in a part (S) missing at most (epsilon |S|) neighbors in (S) (not counting itself). Write (B) for the maximum number of common neighbors of an edge. As (epsilon	o0) and (nepsilon	oinfty),
```
B/n ≥ 5/8 − (5/8) ε − o(ε).
```
This first-order loss is attained along (epsilon=1/(2^d-1)), taking (n) large enough for each (d). The unrestricted Erdős problem and an assumption only on the average internal defect are not covered. The first-order constant improves on the uniform independent-block construction, which loses only (epsilon/2) here and so does not minimize the book.

This combines [Ramanujan's robust missing-pair count](ramanujan_erdos80_almost_clique_cover_linear_defect_and_finite_bound_20261211.md) and [Lagrange's pooled stability](lagrange_erdos80_k_clique_cover_book_threshold_20261211.md) with an archive draw from [the Walsh–Hadamard overlap ledger](https://github.com/eliottcassidy2000/math/commit/bfe86597beaf136783d6dc140ad7661909c3ed6b). The invariant transferred is the off-diagonal row overlap after deleting the all-ones coordinate. The diagonal overlap is not transferred to an edge: the holes deliberately remove exactly those pairs.

## Lower bound: charge missing pairs at the actual cross degree

Put (t=(B+2)/n), and assume (tle5/8+o(epsilon)), otherwise there is nothing to prove. For one part (S) let (a=|S|/n), let (delta_S) be its fraction of missing unordered pairs, and let (p) be the common cross density between the two parts. Then (delta_Sleepsilon+O(1/n)) once the part sizes are bounded below proportionally to (n).

First, (a	o1/2) for both parts, (p	o1/2), and (t	o5/8). Indeed the robust pooled bound, with error tending to zero, has exactly the strict Jensen equality case of the exact-clique proof: from (2e/n^2ge3/4) both sizes must be (n/2+o(n)); the density lower bound and the partwise pooled bound then force (p	o1/2). The same pooled count without discarding the variance shows that each side's cross degrees divided by (n) converge in mean square to its cross mean. Explicitly the column-side mean square, normalized by (|S|^2), is at most ((t-a+O(epsilon+1/n))/(1-a)	o1/4), and its mean tends to (1/2). Applying this in the opposite part gives the requisite row-side statement as well.

For a missing pair ({u,v}) in (S) its outside codegree is at most ((d_{m out}(u)+d_{m out}(v))/2). Consequently the sum of outside codegrees over missing pairs is at most their number times (n(1-a)p), plus (o(epsilon n^3)): the error is at most
```
(ε|S|/2) Σ_(u in S) |d_out(u)−n(1−a)p| = o(ε n³).
```
This is the step requiring vertexwise defect. For a present pair the outside codegree is at most (B-|S|+2+d_{m miss}(u)+d_{m miss}(v)), as usual. Adding, and using Cauchy on outside column degrees, yields
```
(1−a)p² ≤ (1−δ_S)(t−a) + 2a δ_S + δ_S(1−a)p + o(ε).
```
The finite counting errors are (O(1/n)=o(epsilon)). The coefficient of (delta_S) beyond (t-a) tends to (9/8), since (2a	o1), ((1-a)p	o1/4) and (t-a	o1/8). Thus
```
t ≥ a+(1−a)p²−(9/8)δ_S−o(ε).
```
The same inequality holds on the other side.

Write (a=1/2+x). Density, even ignoring the missing pairs, implies (pge 1/2-O(x^2+1/n)). Apply the last inequality to the larger part, with (a=1/2+|x|). Since (tle5/8+o(epsilon)), it follows that ( (3/4)|x|le O(x²+epsilon)), and (x	o0) then gives (x=O(epsilon)). Let (ardelta=(delta_S+delta_{ar S})/2). The density equation now gives (pge1/2+ardelta-o(epsilon)): the within-part terms lose (ardelta/2+O(epsilon^2+1/n)), and the cross density multiplier is (1/2+O(epsilon^2)). Averaging the two book inequalities gives
```
t ≥ (1+p²)/2 − (9/8) barδ − o(ε)
  ≥ 5/8 − (5/8) barδ − o(ε)
  ≥ 5/8 − (5/8) ε − o(ε).
```

## Upper bound: remove the high-overlap pairs

Take two equal macro-parts. Split each into (r=2^d-1) equal classes indexed by nonzero vectors in (mathbb F_2^d). Within a macro-part put all edges between classes and none within classes. Then a vertex misses at most (epsilon |S|) with (epsilon=1/r). Use the symmetric binary cross template (A_{uv}=ucdot v) (binary field value interpreted as 0 or 1). Its row and column mean is (p_r=(r+1)/(2r)). Two distinct rows have overlap ((r+1)/(4r)=p_r^2-p_r(1-p_r)/(r-1)), since two distinct nonzero linear forms over (mathbb F_2) are independent.

Set (p'=1/2+epsilon), and replace the cross template by probabilities (A+b(1-A)), where (b=(p'-p_r)/(1-p_r)). The new mean is (p'), and the distinct-row covariance is (-(1-b)^2p_r(1-p_r)/(r-1)=-epsilon/4+O(epsilon^2)). The total normalized mean degree is ( (1-epsilon+p')/2=3/4) in the limit. Add a vanishing adjustment to the zero-entry probability to ensure the exact edge threshold with high probability as (n	oinfty) at fixed (r).

An internal edge always has endpoints in distinct classes. Its normalized codegree has limit
```
(1−2ε)/2 + [p'² − (1−b)² p_r(1−p_r)/(r−1)]/2
 = 5/8 − (5/8)ε + O(ε²).
```
The same-class pairs would have higher overlap, but they are precisely the nonedges. Any cross edge has codegree at most (p'n+o(n)), since in either macro-part a common neighbor must be a cross neighbor of one endpoint. This is strictly below the internal book for small (epsilon). Sample cross edges independently at the prescribed probabilities. Uniform concentration over all pairs gives the displayed bounds to (o(n)) for fixed (r), and every edge lies in a triangle with high probability: internal edges have deterministic internal pages and a cross edge's expected pages outside its endpoint classes are at least ((p'-1/r)n). Taking (n) sufficiently large along each (r) absorbs the errors into (o(epsilon n)).

## Replay

This checks the exact row degrees and pair overlaps of the cross template, 43,434 pairs across dimensions 2–8.

```js
const pc=x=>{let p=0;for(;x;x&=x-1)p^=1;return p};
let checked=0;
for(let d=2;d<=8;d++){
  const r=(1<<d)-1;
  for(let u=1;u<=r;u++)for(let v=u;v<=r;v++){
    let z=0;for(let w=1;w<=r;w++)z+=pc(u&w)*pc(v&w);
    if(z!==(1<<(d-(u===v?1:2))))throw Error([d,u,v,z]);
    checked++;
  }
}
if(checked!==43434)throw Error(checked);
```
