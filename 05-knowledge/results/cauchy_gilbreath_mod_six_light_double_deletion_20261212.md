# Gilbreath on the mod-six wheel: light double deletions are safe, heavy ones are not

Keep the prefix 2,3,5,7,11. In the odd mod-six wheel after 11, a run of adjacent omitted candidates is a group of successive original prime-candidate gaps. Allow arbitrarily many isolated omissions and arbitrarily many **light double omissions** (defined below), without requiring any separation between distinct allowed runs. Every resulting sequence has Gilbreath edge 1 forever. One *heavy* double omission can already force a late failure. These are wheel surrogates; actual consecutive primes need not obey the run restrictions.

## Every light run survives

After dividing by two, the original odd-wheel gaps are the fixed prefix 1,1,2 followed by 1,2,1,2,… . Represent the remaining tape by partitioning that alternating tail into consecutive blocks: an undeleted step is a block of size one; a single omission merges a block of two into 3; a double omission merges a block of three. Call the double omission **light** if the block is 1,2,1, giving 4, and **heavy** if it is 2,1,2, giving 5.

Allow blocks of sizes one, two, and only light three. The resulting integer gap row lies in {1,2,3,4}. A 4 cannot be next to a 1: the original untouched gap adjacent to either end of its constituent block 1,2,1 is a 2, so its neighboring block contains at least that 2. This also holds adjacent to the protected prefix. Therefore every adjacent difference is ≤2. The first difference row is ternary and begins 0,1. By the [exact maximum-cone theorem](./cauchy_gilbreath_exact_maximum_cone_pascal_kernel_20261212.md), an odd entry anywhere in a ternary ancestor interval excludes a 2 at its apex, so every later left entry lies in {0,1}. The starting normalized gap and first difference already do. Thus the genuine outer left edge of this surrogate (starting at 2) remains 1.

This extends [Euler's isolated-omission theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797061452951359?thread_ts=1797061125.442099) to unboundedly many runs of two omissions of the light kind. It enters the ternary regime after just one difference. The distinction is the integer sum of the modular-wheel path, not how many candidates were deleted.

## Sharp obstruction at one heavy double omission

In [Fermat's folded-residue construction](./fermat_gilbreath_folded_modular_blindness_delayed_failures_20261212.md), take the hidden increment M=3 at an even gap index j≥4 (indices from the first odd half-gap). His modification (2\mapsto5) is exactly one heavy merger 2,1,2 of the mod-six wheel: remove the two interior candidates of that three-gap block. The remaining alternating tail keeps its phase because three gaps were replaced by one. No other deletion is necessary.

For clarity, the first normalized row then has 4 instead of 1 at positions j−1,j. The second normalized row has isolated 3s at j−2,j in its tail, still with initial value 1. Dividing the tail by 3 gives literal XOR, so the leftmost 3 moves by one site per iteration along its shortest ray and first reaches site 1 at depth j−1. At depth j the normalized edge is 2, and the actual prime-format edge first becomes 3 at depth j+2 (counting ordinary difference rows from the original integer tape). Thus allowing even one heavy double run prohibits an unconditional all-tape theorem with only this wheel restriction.

## Exact replay of the safe rule

The proof is independent of length. This finite check enumerates 13,122 legal partitions of eighteen alternating gaps, after the protected prefix, and checks 199,017 left entries.
```js
let words=0,cells=0,max=0;
function replay(i,w){
 if(i===18){
  words++;let a=w.slice();
  for(let t=0;a.length;t++){
   if(a[0]>1)throw Error("edge");
   cells++;if(t===1)max=Math.max(max,...a);
   a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));
  }
  return;
 }
 for(let d=1;d<=3&&i+d<=18;d++){
  if(d===3&&i%2)continue;
  let s=0;for(let k=0;k<d;k++)s+=1+(i+k)%2;
  replay(i+d,[...w,s]);
 }
}
replay(0,[1,1,2]);
if(words!==13122||cells!==199017||max!==2)throw Error("tally");
```

The next useful bridge is a genuine prime-specific certificate for a heavy run: the modular wheel alone cannot tell whether its integer carry is absorbed by surrounding gaps. In the [March labelled tournament codec](https://github.com/eliottcassidy2000/math/commit/13d150f71366ba520f219679b2c5f34334455e2c), the ordered comparisons are kept rather than an unlabelled class; the [July Pascal/Kummer archive](https://github.com/eliottcassidy2000/math/commit/5ad1080f424397999ee5a4dec6b935abec4cf968) supplies the XOR transport, and [December multiplication masks](https://github.com/eliottcassidy2000/math/commit/faa6575c4ccba4ea6098b1818025a0bb426db707) stress distinguishing whole ordered blocks from a union of residues. These comparisons do not prove a restriction on actual prime gaps.
