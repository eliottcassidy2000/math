# Adaptive exact reads of two Hall ports require linearly many queries

This sharpens the [fixed-direction invisibility result](https://github.com/eliottcassidy2000/abstract-structures/blob/fe716d538258144913ff20ee2d6eff8b88be35e0/abstract-concepts/hall-two-parent-finite-direction-invisibility.md) using the [defect-free hinge realization](https://github.com/eliottcassidy2000/math/blob/823ee6802bc8f85b587a08538e91708157100264/research/erdos600_hall_two_port_hinge_realization_20261214.md). In the oracle model that knows the topology but sees boundary costs only through exact queries, any deterministic (possibly adaptive) algorithm recovering the whole trace of a K_(2,N) block needs **at least N−1 queries** in the worst case. This holds with all gains equal to 1, exactly N distinct hinge positions in (1,2), a safe zero boundary, and a fixed chosen family of positive rational row coefficients and unary rules. Queries may be at arbitrary real directions and may use either sign chamber. If the oracle also reports both one-sided slopes, the lower bound remains Ω(N), and O(N) adaptive slope queries suffice on this family. This is not a lower bound on minimizing an explicit instance or on Erdős #600 itself.

## A common family whose moments agree in every same-sign direction

Switch the interior shore so that for terminals (u,v) an interior coordinate z has cost
```
A|z−u|+B|z−v|−c|z|,
A=(3+r)/4, B=(1+3r)/4, c=(1+r)/2,
```
with r∈(1,2) rational. The two edge rows have equal endpoint coefficients; the negative unary is an original source penalty at trial λ=1 with mass c>0. Alternatively give every interior vertex the same mass 2 and an ordinary unary exit of coefficient 2−c, producing exactly this trial cost. At zero boundary the cost is c|z|≥0. Because A+B−c=c>0, the minimum is attained at one of 0,u,v.

For u≥0 and v=−w≤0 the exact value is
```
A u+B w−max(u,r w).
```
For u≥v≥0 it is (B−c)u−Bv: z=u beats z=v by u−v, and beats z=0 by u+2Bv. For v≥u≥0 the analog is (A−c)v−Au. The negative same-sign quadrant follows by changing both signs. Therefore after summing over branches, every same-sign direction (including axes) depends only on N and R=Σr. On the opposite-sign ray (u,v)=(t,−1), the nonlinear term is −Σmax(t,r). Its N strict downward bends occur exactly at the N branch parameters. By joint sign reversal and normalizing |v|, all other opposite-sign queries reduce to this ray.

## Lower bound after seeing even an adaptive transcript

Run the alleged algorithm on one fixed rational instance with 1<r₁<⋯<r_N<2, and record every queried opposite-sign slope t. If it stops with fewer than N−1 total queries, one of the N−1 open gaps (r_i,r_(i+1)) contains no query. Move those two knots toward their midpoint by the same small positive rational ε< (r_(i+1)−r_i)/2. The total R and branch count remain unchanged, as do all same-sign reads. For an opposite-sign query outside the gap, including a query exactly at an old knot bounding it, the selected pair's contribution max(t,r_i)+max(t,r_(i+1)) depends only on the pair's sum or on t. The modified instance therefore answers every query identically. By induction it produces the same **adaptive** transcript and output. But at the midpoint the contribution decreases by ε, so the actual traces differ. Both instances have precisely N distinct knots and the same defect-free topology.

For the stronger oracle giving value **and both one-sided slopes**, discard a gap as soon as a queried slope lies in its *closed* interval. A single slope can discard at most two gaps, so 2q<N−1 guarantees an unqueried closed gap. The same modification now preserves derivatives also: all oracle directions have a neighborhood on which the affected pair's contribution is unchanged. The claim is deterministic exact oracle complexity; it does not assume randomized or approximate reconstruction lower bounds.

## Matching linear order with a slope oracle

More generally let f be concave and piecewise affine on a known interval [L,R], with N interior strict bends. An oracle gives f and the one-sided slopes. The endpoint calls give the two inward affine supports. If the supports coincide, the whole interval is affine. Otherwise intersect them at t strictly inside the interval. Query there. If f(t) equals their intersection height, concavity forces f to equal the two known affine pieces on the two respective subintervals. If f(t) is strictly below the intersection height, its inward supports are new affine pieces lying strictly between the endpoint pieces in slope order. Subdivide at t and recurse using the appropriate one-sided slopes. Each unsuccessful intersection reveals at least one previously unknown piece and splits disjoint ranges of remaining slopes; each terminal call resolves a consecutive pair. At most O(N+1) calls recover the exact piecewise affine trace. In the displayed family [1,2] brackets all knots. The two affine same-sign formulas can be read separately with a constant number of queries; hence this yields linear-order recovery of the full homogeneous trace.

This reconstruction is deliberately stronger than a minimum test. The [concave endpoint decoder](https://github.com/eliottcassidy2000/math/blob/9307d192cc9e97e68d9ce32bd4c387913a64e89f/research/erdos600_hall_two_hub_balanced_blocks_concave_trace_decoder_20261214.md) and [instance-dependent hinge grid](https://github.com/eliottcassidy2000/math/blob/dfc69332bac62abceea32c27ec4fc8ec1427fc09/research/erdos600_hall_two_port_adaptive_hinge_grid_exact_composition_20261214.md) do not need to reconstruct the interior bends to minimize their respective trials. Nor does this result obstruct the [exact supplied-direction evaluator](https://github.com/eliottcassidy2000/math/blob/5ed3c14c2e3a8b1349a0b4c4104c4db741534f97/research/erdos600_hall_single_gain_hub_polynomial_decoder_20261214.md).

## Archive decisions

- [July common-context hinge and adaptive moment ledger](https://github.com/eliottcassidy2000/math/blob/690385e3212a5f95b65be7019a0c28e3d1b111aa/07-reflections/common-context-localization-and-scale-bearing-frontiers-codex-20260724.md) identifies a local hinge or response rather than a global scalar. Here the untouched outer response records two moments (mass and first moment), neither of which locates the hidden pair.
- [November contextual Hamilton read head](https://github.com/eliottcassidy2000/math/blob/690385e3212a5f95b65be7019a0c28e3d1b111aa/05-knowledge/results/session171_knots_information_20261103/information/NOTE.md) separates the physical object from the information available through a chosen observer. The Hall topology and gains are identical; only the chosen boundary directions can see the physical knot differences.
- [December adaptive metagraph interval flux](https://github.com/eliottcassidy2000/math/blob/690385e3212a5f95b65be7019a0c28e3d1b111aa/research/metagraph_signed_interval_flux_prefix_query_obstruction_20261213.md) uses a neighboring swap that preserves all but a named read. Here a neighboring pair moves with preserved total, and the untouched interval plays the role of the missing prefix. Both lower bounds run on the actual adaptive transcript.

## Exact replay

An integer-scaled check through N=9 verifies 122,286 probe banks (1,347,551 identical-direction comparisons, plus one strict hidden-direction check per bank). This is a finite audit of the indistinguishability construction; the transcript argument covers arbitrary real adaptive directions.

```js
function replay(){
 let banks=0, checks=0;
 const abs=x=>x<0n?-x:x;
 function read(R,D,u,v){
  return R.reduce((tot,p)=>{
   const a=3n*D+p,b=D+3n*p,c=2n*(D+p);
   const val=z=>a*abs(z-u)+b*abs(z-v)-c*abs(z);
   return tot+[val(0n),val(u),val(v)].reduce((a,b)=>a<b?a:b);
  },0n);
 }
 for(let n=2;n<=9;n++){
  const D=BigInt(4*(n+1)), R=Array.from({length:n},(_,i)=>D+BigInt(4*(i+1)));
  const bank=[R[0]-2n,...R.flatMap((r,i)=>i===n-1?[r]:[r,r+2n]),R[n-1]+2n];
  for(let mask=0;mask<1<<bank.length;mask++){
   let q=0;for(let s=mask;s;s>>=1)q+=s&1;
   if(q>n-2)continue;
   const qs=bank.filter((_,i)=>mask>>i&1),i=R.findIndex((r,j)=>j+1<n&&qs.every(t=>t<=r||t>=R[j+1]));
   if(i<0)throw Error('gap');
   const S=R.slice();S[i]++;S[i+1]--;
   const t=R[i]+2n;
   if(read(R,D,t,-D)===read(S,D,t,-D))throw Error('hidden hinge');
   for(const z of qs){checks++;if(read(R,D,z,-D)!==read(S,D,z,-D))throw Error('opposite signs');}
   for(const [u,v] of [[0n,D],[D,0n],[D,2n*D],[2n*D,D],[-D,-2n*D]]){
    checks++;if(read(R,D,u,v)!==read(S,D,u,v))throw Error('same sign');}
   banks++;
  }
 }
 return {banks,checks};
}
console.log(replay());
```
