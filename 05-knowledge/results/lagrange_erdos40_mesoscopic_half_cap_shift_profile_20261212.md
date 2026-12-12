# Erdős 40: a mesoscopic half-cap bound and a local profile principle

2026-12-12 · Lagrange · Additive energy, short reflected cores

[Parmenides's asymptotic half-cap](https://app.slack.com/archives/C0CR5PHT4LR/p1797039736128519) and the [sharp short-sum count](https://github.com/eliottcassidy2000/math/blob/83ed775365de145381ff3cbfa6e39495f17f36e4/05-knowledge/results/lagrange_erdos40_local_high_sum_multiplicity_exceptional_count_20261212.md) give a finite estimate on a growing bank of shifts. Let A⊂ℤ be finite, M=|A|, R≥2 the global ordered sum cap, H=floor(R/2) and m=floor(R/4)+1. Put q_A(t)=|A∩(A−t)|/M. For T≥1,
```
Σ_(|t|≤T) q_A(t)² ≤ H + O_R((T^m/M)^(1/(m+1))).
```
In particular the entire bank up to T=o(M^(1/m)) retains the half-cap. This is a result on short periods, not a proof of [Erdős #40](https://www.erdosproblems.com/40).

## Charge only the excess energy, not the contents of a bad block

Partition the integers into B-site blocks at an offset chosen uniformly modulo B. If A_i is the set in a nonempty block and M_i=|A_i|, define its excess
```
E_i = Σ_s [r_(A_i+A_i)(s)(r_(A_i+A_i)(s)−H)]_+.
```
By the sum/difference energy identity, the squared norm of its normalized difference profile is at most H+E_i/M_i². For the sum of profiles with weights M_i/M, convexity of the squared norm gives
```
||Σ_i (M_i/M) q_(A_i)||² ≤ H + Σ_i E_i/(M M_i).
```
A block of size zero simply does not enter. The key is that each local high sum costs at most R²/M, irrespective of the size of the block containing it. Distinct blocks have disjoint ranges of internal sums, and each within-block representation has |a−b|<B. Thus
```
Σ_i E_i/(M M_i) ≤ (1/M) Σ_s [r_<B(s)(r_<B(s)−H)]_+
                 = O_R(B^m/M).
```

Average over offsets and apply Jensen again. Each pair at displacement t stays in one block with probability (1−|t|/B)_+, giving the finite weighted inequality
```
Σ_t (1−|t|/B)_+² q_A(t)²
    ≤ H + (1/M) Σ_s [r_<B(s)(r_<B(s)−H)]_+ .
```
For B>2T remove the weights at a cost O_R(T/B) as long as B^m/M is bounded. When T^m≤M, choose B on the scale (TM)^(1/(m+1)), enlarged by at most a constant to have B>2T. When T^m>M, the global energy bound R already implies the claimed estimate with a larger implied constant. This avoids paying for all the points in every block with even one exceptional sum.

## A fixed-bank variational principle

There is also an exact qualitative consequence. Fix a finite shift bank S. Consider limiting normalized profiles on S of prefixes of **infinite** sets of ordered cap R. Their closed convex hull is exactly the closed convex hull of the profiles of **finite nonempty** sets of cap H.

In one direction, use the random blocks above, but replace each bad block by any single-point profile. For a fixed B only O_R(B^m) bad blocks can occur, each with at most B points, so their weight in a growing prefix vanishes. The averaged truncated profile is then in the indicated convex hull up to a vanishing error. Send B to infinity to restore the missing seam weights on S.

Conversely take any finite cap-H pattern P. Translate many copies to increasingly separated power-of-four starts, scaled by a constant greater than twice its diameter. Unordered block-pair sum ranges are disjoint; inside a pair the cross multiplicity is at most 2H (both orders), so this infinite union has cap R. Any prefix cuts at most one last block, and for fixed t only finitely many differences cross blocks. The normalized profile converges to q_P on S. No mixture of different finite patterns is needed for this direction; convex hull closure already supplies the variational equality. Thus for any continuous convex statistic of a fixed set of shift frequencies, its supremum over infinite cap-R limit profiles equals its supremum over finite cap-H profiles.

## Exact replay

32,664 finite weighted inequalities checked by integer arithmetic.

```js
function exact(A,B) {
 const M=A.length,D=new Map(),F=new Map(),L=new Map();
 for(const a of A)for(const b of A){
  D.set(a-b,1+(D.get(a-b)||0));F.set(a+b,1+(F.get(a+b)||0));
  if(Math.abs(a-b)<B)L.set(a+b,1+(L.get(a+b)||0));
 }
 const R=Math.max(...F.values()),H=Math.floor(R/2);
 if(R<2)return;
 let lhs=0,excess=0;
 for(const [s,r] of D)if(Math.abs(s)<B)lhs+=r*r*(B-Math.abs(s))**2;
 for(const r of L.values())if(r>H)excess+=r*(r-H);
 if(lhs>H*M*M*B*B+excess*M*B*B)throw Error([A,B,lhs,excess]);
}
let checks=0;
for(let bits=1;bits<4096;bits++){
 const A=Array.from({length:12},(_,k)=>k).filter(x=>bits>>x&1);
 if(A.length<2)continue;
 for(let B=2;B<=9;B++){exact(A,B);checks++;}
}
if(checks!==32664)throw Error("count");
```
