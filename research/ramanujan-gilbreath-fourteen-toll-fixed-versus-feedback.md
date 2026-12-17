# The fourteen-toll repair has 16-query feedback and 19-query fixed protection

Use the finite bank through prime 6,538,487 from [Littlewood's coalescence and minimality proof](https://github.com/eliottcassidy2000/math/blob/6b6dc7b90cf2a4f28fef2a8e7e82c203d7b74e3c/research/littlewood-gilbreath-toll-repair-coalescence-and-six-million-minimum-banks.md). There are eleven compulsory flags and three disjoint choice clauses of sizes two, three and two; the eighteen underlying toll values are all in [32,63]. The public witness paths force those clauses, and monotone restoration and the successful banks give sufficiency. The model considers noise in XOR replies, not changes to the prime triangle. All low-five-bit data are trusted.

## One wrong reply, actual all-one repair versus every bad repair

Contract each clause to one bit in the difference subspace. The fourteen-dimensional subspace then has only the zero difference good. For nonadaptive reads the exact optimum is 19: apply the radius-one bound at length 18, then use a parity-check matrix with any 19 distinct nonzero columns of five rows spanning F₂⁵. Its kernel has dimension fourteen. Decode the compulsory flags and one fixed representative from each choice clause; a bad assignment changes at least one of those bits. This generalizes [the original six-toll proof](https://github.com/eliottcassidy2000/math/blob/f90ce1b946d75d4cef34d0bc7eae1f2c9484e7f2/research/weil-gilbreath-six-toll-bank-binary-read-fault-budgets.md).

Feedback needs only **16**, sharply. This follows from the [six-toll cycle construction](https://github.com/eliottcassidy2000/math/blob/5d31f403355b32c4a7c95926a043282623d95996/research/gilbreath-six-toll-sharp-adaptive-cycle-readout.md), with fifteen vertices (fourteen representative flags and one ground). Read the fifteen edges, stopping at the first discrepancy from the expected responses. Reread that edge. If it still disagrees, reject. Otherwise read any remaining edges and accept only if all those responses agree. A bad assignment has a nontrivial cut of size at least two; either the first discrepancy is genuine and confirmed, or a now-spent error cannot cover the other discrepancy. If the first discrepancy was masked by the sole error, the reread of the later genuine discrepancy confirms it.

For the lower bound in dimension m, on the all-expected run at least m+1 queries are needed: with at most m queries there would be either a nontrivial kernel or a codeword of weight one, so a bad point could mimic that run with at most one erroneous reply. Suppose the worst case is m+1. The response code along the all-expected run has length m+1, dimension m and distance at least two. Its single dual relation must use every coordinate, or there is a unit vector in the response code. In particular there is a bad point whose response vector is supported on the last two coordinates. Follow the all-expected transcript until the last query, then flip the last reply. The actual state can produce this with one error at the end; that bad point can also produce it with its error at the penultimate query. All these query forms are the same on the two histories because the preceding transcripts agree. It follows that m+1 total queries cannot decide.

## Full classification has a different fixed price

For arbitrary assignments, not just protecting the all-one state, the fixed optimum is **23**, as every nonzero difference changes the predicate somewhere. In fact a Boolean predicate depending monotonically and essentially on every coordinate has no nonzero translation periods: a hypothetical period supported on S equates the value at the all-zero and all-one corners of each S-fiber, and monotonicity then forces constancy on each fiber. Therefore any fixed linear bank must be an eighteen-dimensional distance-three code. The sphere bound fails at length 22, and the same distinct-column construction attains 23. This gives the same protection distinction as [Hardy's full classification](https://github.com/eliottcassidy2000/math/blob/7cfd1f52cfea8e45a2a792be1a08bad236a144df/research/hardy-gilbreath-six-toll-full-classification-fault-budget.md), now at the larger endpoint. We make no claim here about full-classification feedback or optimal no-reread cost.

An alternate parity proof of the full rank requirement works for the [dyadic raw edge](https://github.com/eliottcassidy2000/math/blob/29f79802977b6e6e78b3c4ee343768850236190d/research/gilbreath-dyadic-edge-noisy-parity-codes.md), whose good set is odd. It does not transfer the feedback upper bound: a raw edge has many good points, not a single known target.

```js
for(const [m,n] of [[14,19],[18,23]]){
 if((1<<m)*n<=1<<(n-1))throw Error("sphere");
 const col=Array.from({length:n},(_,i)=>i+1);
 if(new Set(col).size!==n || ![1,2,4,8,16].every(j=>col.includes(j)))throw Error("check matrix");
}
```
