# Two-color wall handoff: exact fault budgets without height recovery

Start with a certified left wall entry one and an even interior in a Gilbreath difference row. The [paired endpoint-mark observer](https://github.com/eliottcassidy2000/math/blob/cdcc409d924ed2042443d988892ffef0ced4ce71/research/heraclitus_gilbreath_pooled_loss_two_endpoint_marks_wall_certificate_20261216.md) with marks 0 and 3 gives a bit F_j for each later handoff: it is one exactly when the first off-wall half-entry b_j is at least two. For the first failing step the wall was still one, so the first F_j=1 is exactly the first failure. After a failure, F does not purport to measure return of the wall to one. An arbitrary subset can be read as one normalized modulo-four differential returning its XOR. Endpoint corrections cancel before the report.

Color the **named depths** red and blue using any certified mark; one available choice is the parity of b_j, obtained from the observed half-gap parity by the [one-sided Pascal layer](https://github.com/eliottcassidy2000/math/blob/cdcc409d924ed2042443d988892ffef0ced4ce71/research/gilbreath-staggered-loss-wall-checksum-interface-runs.md). Assume at most one nonzero F in each color. This sparsity is an extra hypothesis, not implied by Rule 90 or by prime arithmetic. Both colors may have large, unequal numbers of named sites. The question is only whether the wall survives the collar, not where it fails or what the heights are.

**In pooled report units:** one wrong reported XOR gives exact budgets **five fixed, four adaptive**. Two wrong reported XORs give **eight fixed, seven adaptive**. Without reporting errors both exact budgets are two. Each report uses two raw marked evaluations in the specified physical implementation; errors here are on returned normalized bits, not an assumption about how a corrupt raw height propagates to different pools.

## Why only four hypotheses remain

Read any nonzero linear form on (R,B), the respective XORs of the red and blue F bits. The three useful query types are red, blue, and both. Under the promise, R and B are simultaneously the indicators of any bad handoff in their colors; all zero is equivalent to (0,0). One report need never recover a height. The query can be implemented with different physical pools of the same depth support by changing remote endpoints or inserting arbitrary unanchored intervals; the paired-mark identity gives the same useful color form. The theorem concerns fresh pooled reports, not one-time read access to a fixed list of elementary height bits. Do not interpret formally distinct pools as independent errors in any specific hardware or oracle.

For the lower bounds, fix one candidate depth of each color and restrict alternatives to failures at those two marked depths. Every physically allowed subset XOR then acts as one of the three forms on a four-state stencil, regardless of report options elsewhere. These alternatives actually occur in the synthetic parity-compatible integer model even with known colors fixed. At each chosen positive depth prescribe b_j as 0 or 1 for good and as 2 or 3 for bad, selecting the same parity in either case. Other depths may be assigned arbitrary prescribed parity with b_j in {0,1}. Backward nonnegative cumulative sums realize each given lane of first entries. Set b_0=1 at the initial step, so the initial off-wall half-tape is positive everywhere, and double and prepend one; backward integration from 2 gives a strictly increasing tape with every later term odd. This realizes the four binary alternatives without asserting any actual consecutive-prime realization.

## Fixed reports, any lie count

If there are e wrong reports, each of the three nonzero words must differ from the zero word in at least 2e+1 positions; a nearer word shares a radius-e transcript. Let the three nontrivial forms be used p,q,r times. The three distances from zero are p+q,p+r,q+r. Their sum is twice the number of reports, so at least 3e+2 reports are necessary. Counts (e,e+1,e+1) attain the bound, with no requirement that the three nonzero classes be distinguishable from one another. Thus the fixed budget is exactly 3e+2 for any integer e≥0.

## Feedback: exact recursion and replay

Keep a single residual mismatch budget a for the clean state and b_1,b_2,b_3 for the three nonzero states, with negative budgets coalesced at −1. Each useful query is zero on clean and on exactly one of the nonzero states. On reported zero, subtract one from the other two b entries; on reported one, subtract one from a and from the spared entry. Stop when clean or all three rivals have been excluded. A query with a child identical to the present state cannot improve optimum; a shortest decision tree would otherwise contain a same-state subtree of smaller depth. The initial state is (e;e,e,e). Minimization over just these three actions is exhaustive: the lower bound allows even unrestricted subset pooling and repeated query types, and the upper can realize the types as fresh differential reports.

```js
const memo=new Map,clip=x=>Math.max(-1,x);
function depth(a,b){
 b=[...b].sort((x,y)=>x-y);
 if(a<0||b[2]<0)return 0;
 const key=[a,...b].join();
 if(memo.has(key))return memo.get(key);
 let out=Infinity;
 for(let j=0;j<3;j++){
  if(j>0&&b[j]===b[j-1])continue;
  const zero=b.map((x,i)=>clip(x-(i!==j)));
  if(String(zero)===String(b))continue;
  const one=b.map((x,i)=>clip(x-(i===j)));
  out=Math.min(out,1+Math.max(depth(a,zero),depth(a-1,one)));
 }
 memo.set(key,out);return out;
}
const values=Array.from({length:11},(_,e)=>depth(e,[e,e,e]));
if(String(values)!=="2,4,7,9,12,14,17,19,22,24,27")throw Error("depth");
console.log(values);
```

The recursion is an exact finite replay for each specified e; the table is not an unproved formula for arbitrary e. It transfers the [icosahedral recovery ledger](https://github.com/eliottcassidy2000/math/blob/6b484f7fe412defac7ad1ed5217860cd56c5cdc5/research/heraclitus_icosahedral_two_lie_full_cut_syndrome_backbones.md) only as a state-compression principle. Here provenance is tracked as remaining mismatch budget in each handoff hypothesis, not as the exact location of a bad height.

## The bottleneck is the sparse-color promise

Two actual failures in one color would cancel every whole-color form, no matter how many are queried. Without the color promise but with at most two failures in D named sites and truthful arbitrary subset reports, the exact detection budget is instead ceil(log₂(D+1)). The columns of the bank must be nonzero and pairwise distinct; the same condition is necessary on the all-zero branch of an adaptive algorithm. Without even the two-failure bound, all D tests are needed on the unrestricted synthetic stencil. None of these read budgets proves any of the sparsity hypotheses on the actual prime wall.
