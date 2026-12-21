# Widths 128 and 256: exact one-lie budgets for literal Lucas queries

The [width-64 adversarial game](https://github.com/eliottcassidy2000/math/blob/f767c3f87fa321989d84f27e35fbbc88f070a0a8/research/nemenyi-gilbreath-lucas-adaptive-one-lie-exact.md) gives exactly 12 adaptive queries. Here are the next two full widths:

| width | distinct tables | nonconstant literal cuts | minimum with one lie | minimum with one lie and one announced erasure |
|---:|---:|---:|---:|---:|
| 128 | 248 | 373 | **13** | **14** |
| 256 | 503 | 756 | **14** | **15** |

The ordinary one-lie transcript capacity permits 12 and 13 respectively, but neither is possible with literal queries. In each case the failed structural solve visits just four states, including the root. At the winning budgets, every actual table and every possible lie time (including no lie) is replayed: 3,472 cases at width 128 and 7,545 at width 256. These are exact local table-recovery results, not a claim about prime-gap readout.

## Exact faster search

Use [the Lucas representative theorem](https://github.com/eliottcassidy2000/math/blob/fe0457b4a673ffc991b2c832bfa314a011ec1bae/research/gilbreath-lucas-charge-exact-fiber-count-and-adaptive-bit.md) to enumerate addresses below twice the enclosing dyadic width. Generate each full literal table by sliding a single bit register along the padded Lucas support, rather than reconstructing every syndrome window bit by bit. Reversal of bit order is immaterial; it gives a bijection on the literal words.

Order addresses by **bit reversal** before choosing one representative per table. By [the laminar membership theorem](https://github.com/eliottcassidy2000/math/blob/c71085cc6aaf2ab4dfe229ca0d62be8c78110305/research/lagrange-gilbreath-lucas-laminar-fixed-membership-bank.md), every literal yes-set is a dyadic class in raw address order, so is one interval in this order; deleting duplicate tables preserves intervals. The replay additionally checks contiguity for every generated literal question. Therefore one pair of prefix sums per adversarial state prices all candidate cuts without popcounting a mask for each one. Only surviving cuts need a bit-mask transition.

Maintain disjoint A (no lie spent) and B (one lie needed). For a yes cut S, the update is (A∩S, (B∩S)∪(A\S)); the no side is symmetric. With r queries left a branch must have transcript weight at most 2^r, assigning r+1 units to every candidate in A and one to every candidate in B. This is a necessary filter, not treated as sufficient. The recurrence tries every remaining distinct partition up to complement; a question constant on all surviving candidates has a truthful branch that changes nothing and does not help. Stored winning policies are checked by physical literal queries with a forced lie at every possible depth. Finally an additional announced erasure costs exactly one attempt: repeat it for the upper bound; the adversary erases the first query for the lower bound.

## Replay

```js
undefined
for(const [s,k,n,Q] of [[128,13,248,373],[256,14,503,756]]){
 const d=tables(s),a=game(d,k-1),b=game(d,k);
 if(a.answer!==false||a.calls!==4||b.answer!==true||
    b.n!==n||b.Q!==Q||b.checked!==(k+1)*n)throw Error(JSON.stringify([a,b]));
 console.log({s,low:a,high:b});
}
```
