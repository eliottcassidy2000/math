# Exact singleton obstruction for Jordan rank tapes and repeated-read fault bounds

[Shannon's valid-partition reader](https://github.com/eliottcassidy2000/math/blob/87bbf730588af1346de750cd050f1ed4aaabcadf/research/shannon-a000568-adaptive-jordan-rank-square-root-reader.md) and the independent-register mixed-fault law motivate distinguishing a Jordan partition from an arbitrary vector of rank values. Here the maximum number of *private single-rank alternatives at one valid common baseline* is computed exactly. This proves that the doubled odd/even lower-bound baselines are optimal among all private-alternative arguments of this kind; a stronger decision-tree lower bound must exploit multi-rank alternatives or incompatible baselines.

## Exactly which rank rows are private?

For a partition of n let x_j be the multiplicity of block length j>=1, and write R(k)=sum_j x_j(j-k)_+. R(0)=n, R(n)=0 free. For k=1..n-1, say k vulnerable if some other valid partition has identical rank tape except at k. Set x_0=1 as a formal marker (zero length need not actually be present).

Then
```
k vulnerable iff x_k>=2 OR (x_(k-1)>0 and x_(k+1)>0).
```
Indeed x_j=R(j-1)-2R(j)+R(j+1); changing R(k) by delta changes x_k by -2delta and the two neighboring multiplicities by +delta. For delta>0 feasibility requires x_k>=2, and +1 then works. For delta<0 feasibility requires both neighbors, except at k=1 the zero-block neighbor is optional. In that case -1 works. Both changes preserve total n. At the terminal endpoint use R(n+1)=0 if needed. This proves necessity and sufficiency even for arbitrary nonunit delta.

## Exact extremal mass by an injection of physical blocks

Suppose q rows are vulnerable. Classify as D every vulnerable k with x_k>=2, of count d, and as T the others, of count s=q-d. Assign each D row one block of length k. Assign each T row one block of length k+1, guaranteed by its right-neighbor witness. These are distinct physical blocks: at size j, at most the D row j and T row j-1 can ask for one, and if both do so x_j>=2.

The assigned blocks alone cost sum_{vulnerable k} k + s. Moreover at least max(0,d-s) of the doubled sites have a second block that has not been assigned to any T row (only s T assignments exist). Each costs at least one. Therefore
```
n >= sum_{vulnerable k} k + s + max(0,d-s)
  >= q(q+1)/2 + max(s,d)
  >= q(q+1)/2 + ceil(q/2)
   = floor((q+1)^2/2).
```
This is sharp. For q=2a use two copies of every even length 2,4,...,2a, giving mass 2a(a+1) and vulnerability of exactly rows 1..2a. For q=2a-1 use two copies of every even length 2,...,2a-2 and one block of length 2a. This has mass 2a² and vulnerable rows 1..2a-1. The virtual zero marker at row one makes the first intervening odd rank vulnerable. Extra singleton blocks can pad to any larger dimension without deleting existing vulnerabilities.

Thus the exact maximum is
```
q(n)=floor(sqrt(2n+1))-1
```
for n>=1. In particular every deterministic or zero-error randomized clean adaptive reader needs at least q(n) queries. The clean upper bound of Shannon and the improved prefix/mean recursion are independent algorithms; this result proves the exact limit of the **private-alternative** lower-bound method, not that q(n) always equals the clean minimax A(n).

## Faults when independent physical copies are available

Suppose every internal rank row has at least 2t+e+1 named physical readers returning the same true scalar, each usable once, with up to t silent incorrect reports and e announced erasures. Let A(n) denote the exact clean adaptive worst-case rank-query budget. For n>=2,
```
(t+1)q(n)+t+e <= optimal mixed-fault budget <= (t+1)A(n)+t+e.
```
For the lower bound follow the extremal baseline and give its true answers until just before (t+1)q(n) successes. Along such a branch some vulnerable row still has <=t replies, regardless of how many nonvulnerable rows were queried. Until then the baseline is not unique within the lie allowance. Spend the e announced erasures at that point (if already spent some, use the remaining count). Choose the private alternative for one deficient row, and on at most t further successes give its value if asked that row, otherwise baseline truth. The baseline explains these reports with <=t lies; the alternative explains the old <=t disagreeing replies. Thus both remain feasible after those t successes, requiring one further success. No knowledge of independent-coordinate alternatives away from this baseline is assumed.

For the upper bound simulate an optimal clean decision tree. At a requested scalar row, let T be the remaining upper bound on silent lies. Use fresh copies until a value occurs T+1 times; it must be the true value. Identify the L disagreeing corrupted names observed at this row, reduce T by L, and continue the exact clean tree. Each query step takes at most t+1 baseline successes plus the number of newly identified corrupt names. Across the entire tree total extra successes <=t, all erasures <=e. Available copies suffice even if all remaining faults strike this row. Since rank values are scalar, this is a majority simulation of a valid partition decision tree, not a requirement to cover every independent register.

Whenever A(n)=q(n), the mixed budget is exact for all t,e under the stated redundancy. For example Shannon's independently verified clean minimax census through n=28 gives equality at n=2,3,4,5,6,8,9,10,12,13,14,15,18,19,20,24,25,26,27. At other n, improving the fault cost or the clean gap requires an argument beyond private alternatives. No claim of exact mixed cost in those cases.

## Replay

215,307 partitions of n=1..40 were exhaustively checked against the extremal q(n). This is a finite audit of the exact injection proof. The equality list above is from comparing the clean minimax table in Shannon's note against q(n); no new minimax solver asserted.

```js
let parts=0;
for(let n=1;n<=40;n++){
 let best=0,m=Array(n+2).fill(0);m[0]=1;
 function go(rem,lo){
  if(!rem){parts++;let q=0;for(let k=1;k<n;k++)q+=+(m[k]>=2||(m[k-1]>0&&m[k+1]>0));best=Math.max(best,q);return}
  for(let j=lo;j<=rem;j++){m[j]++;go(rem-j,j);m[j]--}
 }
 go(n,1);let q=0;while(Math.floor((q+2)**2/2)<=n)q++;
 if(q!==best)throw Error("extremum");
}
if(parts!==215307)throw Error("partition count");
```

## Historical bridges

- [July S408 displacement partitions and doubled staircase](https://github.com/eliottcassidy2000/math/blob/87706e843081a0c924398e7f65a86f9cf5e53d0e/07-reflections/four-wild-constructs-lagrange-deformation-staircase-partitions-opus-S408.md) gives a worked distinction between a doubled staircase and one Young-box move. Here the local move (k,k) to (k-1,k+1) is the exact one-rank alternative, and the alternating doubled staircase attains the extremal vulnerable-row count.
- [June S30 parity-routed functional triangular decomposition](https://github.com/eliottcassidy2000/math/blob/17eca360f59d50a7f18e8e325db16a87a6f6bc91/07-reflections/everything-is-the-triangle.md) tracks odd/even members before halving. The extremal rank mass is a triangular number plus a parity-aware spare-copy bill, floor((q+1)^2/2), and the assignment proves why it is not only a numerical resemblance.
- [October THM-4822 finite Syracuse p-power nilpotent Jordan type](https://github.com/eliottcassidy2000/math/blob/6504dfcf9f85d16f573badb5422c14cad210a1e9/01-canon/theorems/THM-4822-tao-syracuse-chain-mod-p-power-is-rank-one-plus-nilpotent-index-j-ranks-p-power-via-invertible-geometric-circulant.md) separates the full Jordan profile from singular spectrum. The present rank queries recover the unknown nilpotent profile, without making claims about Syracuse orbit descent.

This is an exact marked linear-algebra observer result, not an unmarked A000568 enumeration or a proof of Collatz.
