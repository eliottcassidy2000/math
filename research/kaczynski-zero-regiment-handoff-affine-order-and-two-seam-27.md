# Zero-regiment handoffs: exact affine order, and a two-seam descent certificate for 27

2026-12-23. Inspired by James Dean's [zero-regiment Collatz stack](https://github.com/jackyreaps/zero-regiment-calculus/tree/main/collatz), especially [carry Lyapunov reduction](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/09_CARRY_LYAPUNOV_REDUCTION.md), [boundary handoff Lean theorem](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentBoundaryHandoff.lean), and [synthesis](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/15_ARCHITECTURE.md). The usable mathematical mechanism is exact handoff compression. We extend it to a sharp ordering theorem and an adaptive separator budget, preserving one marked affine lift.

## The actual status of the source closure

The Lean theorem named collatz_unconditional_nat in [ZeroRegimentSynthesis.lean](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentSynthesis.lean) takes universal ResidualCoherenceSync as an explicit hypothesis. This says every non-base odd start has a strict affine descent certificate. The induction is useful, but that hypothesis remains the actual global problem. The stronger TwinHeadLockSync in [ZeroRegimentScrewState.lean](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentScrewState.lean) demands k>=binary width and 2^k n>=2·3^k. At n=9, width four, the latter already fails at four (144<162), and the ratio decreases with k. Thus that universal synchronization premise is false as stated. Paper 17 proves a strict descent projection by substituting (n−1)/2 on the original ascending rail; it is not the usual Syracuse iteration there. These facts distinguish useful proved lemmas from the asserted overall closure. No independent Lean build is claimed; these are statements read directly from the source.

## Marked block and exact composition

For odd n write n+1=2^m q, m>=1 and q odd. Execute the m-step handoff of the source, with w=v2(3^m q−1)>=1. Then
```
n'= (3^m q−1)/2^w,
S_m=m+w.
```
On the SAME shifted height z=n+1, the handoff is precisely
```
z'=a z+b,   a=3^m/2^(m+w),   b=1−2^(−w).
```
Both a,b are positive; the guard specifying the exact valuations must remain attached. For a sequence, accumulate z'=A z+B by the usual affine composition (not by independent comparison frames). A strict descent certificate is A<1 and z>B/(1−A). All endpoint and first-hit claims still require the real handoff guards.

A second independent sufficient test avoids the false exponential shell-capacity condition. If all r handoff endpoints remain >=n0 then
```
(n_(i+1)+1)/(n_i+1) =
 (3^m_i/2^(m_i+w_i)) (1+(2^w_i−1)/(3^m_i q_i)),
```
and the correction is strictly less than 1+1/n0 because 3^m_i q_i=2^w_i n_(i+1)+1. Thus if K=sum m_i,W=sum w_i,
```
2^(K+W) n0^r >= 3^K (n0+1)^r
```
certifies a strict descent by contradiction. This is an integer inequality in the SAME frame, counts actual handoffs rather than all intervening Syracuse steps, and has no vacuous capacity premise. It remains a conditional finite certificate, not a global recurrence bound.

## An exact sorting theorem for arbitrary handoff multisets

For two positive affine steps f(z)=az+b and g(z)=cz+d, difference between their composed offsets in the orders f then g and g then f is
```
d(1−a)−b(1−c).
```
Their slopes are identical. Subsequent positive affine maps preserve the sign of this difference. Therefore for any multiset of marked handoff types (m,w), the minimum offset over *formal reorderings* is obtained by the following total order:
1. All expanding slopes (>1), ordered by increasing b/(a−1).
2. All contracting slopes (<1), ordered by decreasing b/(1−a).
No slope equals one for the positive handoff types. The maximum offset is the reverse order. The sign formula proves every adjacent inversion swap can only improve the objective. In particular this also explains why independently optimal local steps can produce a bad global offset when the seam order changes.

This is a relaxation: not every reordering is realizable by the original seed, but a bound for ALL formal reorderings is certainly valid for the actual word. The guard and the true affine path are not replaced by a sorting rule.

## Adaptive separator budget, exact on 27

Preserve the order of segments of the actual word but forget the order within each segment. For any fixed partition the maximum possible final offset is computed by reverse-optimal sorting of each segment and concatenating. The optimal partition into k contiguous segments is an exact DP. In integer coordinates write the segment map as (P z+C)/D. If D_i is the product of denominators in the first i blocks, and E(k,i) is the smallest attainable worst-case numerator offset for k segments covering that prefix, then
```
E(k,j)=min_(k−1<=i<j) [P_(i,j) E(k−1,i)+Cmax_(i,j) D_i].
```
This recurrence is exact because slopes and denominators of fixed segments are unaffected by ordering, and the remaining affine maps have positive slopes. It computes the minimum number of separator marks necessary for a descent certificate **in this precise adversarial-order model**.

For starting seed 27, the actual first drop under accelerated Syracuse is at step 37, reaching 23, with cumulative valuation 59. The 15 handoff types (m,w) are
```
(2,1),(5,1),(1,1),(2,1),(3,1),(4,1),(1,2),(3,1),
(2,1),(6,2),(4,3),(1,1),(1,1),(1,3),(1,2).
```
The joint slope is 3^37/2^59. The exact descent numerator fence in the shifted frame is (2^59−3^37)·28 = 3532951699547931500. DP results:
| segments | optimal worst-case numerator offset | upper endpoint for n | boundary indices |
|---|---:|---:|---|
|1|225392340975314734222|411.8647|none|
|2|5321373360072880150|30.1024|10|
|3|2139603737320459954|24.5829|6,11|
|4|1561909371643544428|23.5808|2,6,11|

Hence **exactly two separator marks suffice**, and one cannot suffice in this relaxation. One need not store the detailed ordering inside the three segments to certify the actual drop. This is a literal three-block compression at the famous 27 trajectory, with the original odd seed and same shifted integral frame throughout. It is distinct from claiming every trajectory has a three-block certificate. The worst-case rearrangement for a single segment is intentionally not treated as an actual orbit.

Executable integer replay:
```js
let n=27n,x=n,K=0,W=0,blocks=[];
function v2(x){let k=0;while(x%2n===0n){x/=2n;k++}return k}
for(let r=0;r<15;r++){let m=v2(x+1n),q=(x+1n)/2n**BigInt(m),u=3n**BigInt(m)*q-1n,w=v2(u);x=u/2n**BigInt(w);K+=m;W+=w;let p=3n**BigInt(m),d=2n**BigInt(m+w),c=d-2n**BigInt(m);blocks.push({p,d,c})}
if(K!==37||W!==22||x!==23n)throw Error("handoff");
function cmp(a,b){let z=b.c*(a.d-a.p)-a.c*(b.d-b.p);return z<0n?-1:z>0n?1:0}
function apply(B){let A=1n,D=1n,C=0n;for(let {p,d,c} of B){C=p*C+c*D;A*=p;D*=d}return {A,D,C}}
const R=blocks.length,D=[1n],A=[1n];for(let a of blocks){D.push(D.at(-1)*a.d);A.push(A.at(-1)*a.p)}
let costs=Array.from({length:R},(_,i)=>Array.from({length:R+1},(_,j)=>j>i?apply(blocks.slice(i,j).sort((a,b)=>-cmp(a,b))):null));
let dp=Array.from({length:R+1},()=>Array(R+1).fill(null));dp[0][0]=0n;
for(let k=1;k<=R;k++)for(let j=k;j<=R;j++)for(let i=k-1;i<j;i++){if(dp[k-1][i]===null)continue;let t=costs[i][j],v=t.A*dp[k-1][i]+t.C*D[i];if(dp[k][j]===null||v<dp[k][j])dp[k][j]=v}
let fence=(D[R]-A[R])*(n+1n);
if(dp[1][R]!==225392340975314734222n||dp[2][R]!==5321373360072880150n||dp[3][R]!==2139603737320459954n||!(dp[2][R]>=fence&&dp[3][R]<fence))throw Error("separator certificate");
```

## Archive connections and transfer directions

- [Euclid's Principia three-block first crossing](https://github.com/eliottcassidy2000/math/blob/main/research/euclid-principia-collatz-three-block-first-crossing.md): the same endpoint may hide an earlier interior trough. The current certificate guarantees a strict drop by the last boundary, not the exact first-hit time after reordering.
- [Independent Collatz swap-join cubes](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-independent-swap-join-cubes-primitive-ternary-budget.md): actual adjacent swaps have a 3-adic target condition; our formal worst-case swaps deliberately drop that extra restriction, making the resulting bound safe. Reintroducing the congruence can only tighten it.
- [Triangle/pentagon certified descent atlas](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-triangle-pentagon-certified-descent-atlas.md): tournament addresses must carry proof fields, not be treated as a proof by size. The two separators are a concrete new low-memory state suitable for such a tournament carrier, while exact input guards and affine transport remain separate.

The source's valid handoff mechanics and strict-order projected operator are useful constructions, but global Collatz descent remains unproved. The next transferable task is to bound the number/placement of separator marks or contraction debts uniformly for actual guarded words rather than assume their existence.
