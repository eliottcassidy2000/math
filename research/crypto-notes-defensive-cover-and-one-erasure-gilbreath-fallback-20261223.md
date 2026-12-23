# Defensive cover and a one-erasure-safe Gilbreath coarse bank

Source: [Anthropic crypto-notes 000011, Chapter 2](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000011-bitcoin-upgrade/02-disabling.md). The chapter proposes a *cover condition* for defensive protocol migration: retaining a fallback leaf is not enough; the parties need the already authorized fallback for the same semantic transaction, unavailable coordination must not be required, joint fallback use must not create new permissions, and deadlines need a separate delay budget. The paper treats signatures ideally for this argument. This note translates that defensive proof pattern into a purely mathematical measurement system; it does not analyze any real wallet or cryptanalytic technique.

## An exact analog: a fallback must cover the same named block
The [exact-erasure frontier](https://github.com/eliottcassidy2000/math/commit/8935366f00acd9a0f12076857300215792e8d5ba) saves one integer gap read per E block, with its first gap parity supplied. The [binary-readiness certificate](https://github.com/eliottcassidy2000/math/commit/90277735dce30102347e8a536b784e702093e739) permits all positive adjacent-sum gauges; it needs no parity bit but retains only binary invariant-set membership. The [hybrid frontier](https://github.com/eliottcassidy2000/math/commit/c4de3402494085092645433eb42ee562467274bc) handles a mixture of these named types.

To protect against ONE lost parity read, require each chosen E block to possess a B fallback on exactly the same interval, for all parity choices. Pair spacing must be >=max(dE_i,dE_j). Why: with no loss, E/E requires only min of the E depths; if one parity read is erased, that block falls back to B, and a mixed pair requires only the depth of the remaining E block. Taking the maximum covers both possible single failures. The fallback's B depth does not need to equal its E depth, because the other E perturbation disappears before interacting with it. This is strictly less restrictive than demanding every pair of B cones can meet prematurely. No more than one missing bit is assumed; with two arbitrary losses, both fallback B cones can interact and the max of their B depths must be included instead.

Given a known erasure location, every unaffected block is checked with the supplied parity. The erased block is checked for the whole positive gauge interval. The mixed compatibility proof applies to every possible failure site, not one chosen in advance. A verifier may choose any feasible representative of the erased block; all other local erasure tests are independent of that choice until they erase, and the erased block's binary outside boundaries are unchanged by those other blocks at times when they could meet. Thus defensive fallback does not require reconstructing the missing bit.

## Exact finite result
Intersect the same 48,433 E candidates with the same 136,367 B candidates by named (start,length); 48,220 have both certificates. Weighted interval scheduling using max of E depths gives 923 blocks, 2409 individual ambiguous raw heights, maximum B readiness 64. This is count-optimal within the one-loss pairwise compatibility model. It uses 15,461 integer reads plus at most 923 individual parity reads, and remains valid if any one of the latter is missing. All 2,773 E and 5,353 B single-block alternatives replay exactly against the reconstructed coarse representative. Leading entries through row 64 cold, full row 64 binary. This is a finite certificate on the first 16,384 half-gaps, not a prime distribution estimate or a proof of infinite Gilbreath.

## Replay structure
Use the public generators in the two preceding notes to obtain E and B candidates. Map B by interval, retain E only when same interval has a B certificate; attach its depth and unrestricted gauge range. Then weighted DP for exact maximum number of selected blocks:
```js
const n=g.length,D=16,Bmap=new Map(Bs.map(c=>[c.a*16+c.len,c]));
let ends=Array.from({length:n+1},()=>[]);
for(let e of Es){let b=Bmap.get(e.a*16+e.len);
 if(b)ends[e.a+e.len].push({...e,dB:b.d,loB:b.lo,hiB:b.hi})
}
let dp=Array.from({length:D+1},()=>new Int32Array(n+1)),ptr=Array.from({length:D+1},()=>Array(n+1).fill(null));
for(let e=1;e<=n;e++){
 for(let d=1;d<=D;d++){dp[d][e]=dp[d][e-1];ptr[d][e]=ptr[d][e-1]}
 for(let c of ends[e]){let best=0,pa=null;for(let h=1;h<=D;h++){let a=c.a-Math.max(h,c.d);if(a>=0&&dp[h][a]>best){best=dp[h][a];pa=ptr[h][a]}}
  if(best+1>dp[c.d][e]){dp[c.d][e]=best+1;ptr[c.d][e]={c,prev:pa}}
 }
}
let d=1;for(let h=2;h<=D;h++)if(dp[h][n]>dp[d][n])d=h;
let sel=[];for(let p=ptr[d][n];p;p=p.prev)sel.push(p.c);sel.reverse();
console.log({candidates:ends.flat().length,blocks:sel.length,gaps:sel.reduce((s,c)=>s+c.len,0)})
```
For each selected block check its E degree against the reconstructed reference for same-parity offsets, and B readiness/boundary for every offset. Full proof of those finite local checks is in the prior linked generators. This is the mathematical analogue of pre-authorizing a fallback on the *same action*, before the missing read occurs, preserving the downstream property even though the exact state changes.

## Other first reading crosslinks
- [000211](https://github.com/anthropics/crypto-notes/tree/main/notes/000211-partition-rank-vs-analytic-rank): the described rank-peeling proof avoids a growing extension field by using geometric rounds with ever smaller residual rank. This suggests budgeted multiscale repairs rather than forcing the full error to vanish in one round. The general result is a source-reported theorem; the proof paper and Lean still need individual review.
- [000215](https://github.com/anthropics/crypto-notes/tree/main/notes/000215-modulo-orientations-from-networks): least-energy current under a discrete boundary residue lattice, with spanning-tree packing controlling edge leverage, relates directly to prior Mondrian seam projectors and our exact spatial-cost prefix graphs. It is a structural link, not a conversion of flow into a Gilbreath proof.
- [000201](https://github.com/anthropics/crypto-notes/tree/main/notes/000201-delsarte-lp-limit): an optimal relaxed distance histogram need not be realizable by actual codewords. This is exactly the distinction between the Gilbreath synthetic wheel model and named consecutive-prime data; actual primality requires unscaled gap constraints. The reported asymptotic result is not independently checked here.
