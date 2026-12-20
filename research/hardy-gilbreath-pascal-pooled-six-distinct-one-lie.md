# Six pooled Pascal parity questions, without reusing a question

For the [twelve-input, four-toggle Pascal rise clock](https://github.com/eliottcassidy2000/math/blob/1bdb970b9cbaf85efab0e28b739fdbb504a5e925/research/gilbreath-pascal-rise-clock-sharp-parity-witnesses.md), six adaptive **distinct** pooled XORs are necessary and sufficient to certify death against one silent error and no erasures. This is the marked finite parity model, not an interval-read or prime-gap claim. [Heraclitus](https://github.com/eliottcassidy2000/math/blob/e395ef865d52e259d1bd02d2e850ee55f1cf5663/research/heraclitus-gilbreath-pascal-pooled-noise-exact-griesmer.md) gives seven fixed queries. [Hadamard](https://github.com/eliottcassidy2000/math/blob/7b98f0154f5054bf4a8cc68606a7307f50390a1a/research/hadamard-gilbreath-pascal-pooled-adaptive-exact-griesmer.md) gives the adaptive budget with repeated queries allowed. Here the physical lift removes the repeated query.

In fact, let the marked word have support S of size k≥2 and have at least two unused coordinates u,v. The bad words have weight at most k−1. All pooled XORs in toggle coordinates are available because the Pascal transform is invertible. Normalize reports relative to the marked word, so an honest marked response is zero. Write x_i for normalized coordinate differences.

1. Read all k coordinates in S. Reject if two or more reports disagree.
2. With one disagreement, at i, ask x_i+x_u and x_i+x_v. Accept only if both agree. On the marked word the lie has already been spent. A viable bad word must be missing i alone (it then has no outside ones) or i and one other marked toggle (it then has at most one outside one, and has spent its lie). In either case both new replies cannot agree.
3. With no disagreements, ask the parity of S and the parity of S∪{u}. Accept unless both disagree. A viable bad word must be missing exactly one marked toggle, have spent the lie, and have no outside ones. Both replies then disagree.

Each selected probe on a branch is distinct. For the lower bound, restrict to deleting nonempty subsets of S. Give k honest replies first. The k probes restricted to S form either a singular map (a nonzero deletion has distance zero) or a square invertible map (some deletion has distance one). On the next question give that bad tape's reply. Both tapes are then consistent with at most one lie. Thus k+1 questions cannot suffice even with rereads. The proof shows why two spare coordinates help: losing a marked toggle frees at most one extra one per additional deletion, so the two distinct lifts cannot be masked together.

## Replay of the marked instance

```js
const pop=x=>x?1+pop(x&(x-1)):0;
const core=[1,2,3,11].map(i=>1<<i), extra=[1,1<<4];
const w0=core.reduce((a,x)=>a|x,0);
let n=0;
for(let w=0;w<4096;w++)if(w===w0||pop(w)<4)for(let lie=0;lie<=6;lie++){
 let step=0, used=new Set();
 function ask(q){
  if(used.has(q))throw Error("repeated probe");
  used.add(q);
  return (pop((w^w0)&q)&1)^+(++step===lie);
 }
 const miss=core.filter(ask);
 const pass=miss.length>1?false:miss.length===1?
   ask(miss[0]|extra[0])+ask(miss[0]|extra[1])===0:
   ask(w0)+ask(w0|extra[0])<2;
 if(pass!==(w===w0))throw Error("incorrect verdict");
 n++;
}
if(n!==2100)throw Error("incorrect replay count");
```

Archive comparison: [named half-gap cut rewiring](https://github.com/eliottcassidy2000/math/blob/f6d63cb6e37e8b572baaf381e38bf2e73d4652a5/research/weil-gilbreath-row80-one-wrong-interval-25-adaptive-no-reread.md) gets a fresh check from a spare *physical cut*. Here no interval geometry is used: a spare toggle is safe because the *weight budget of an alternative word* controls the amount of interference. Both transfer a reread strategy only after verifying what it means for the replacement to be fresh.

## The exact spare threshold for every size

The [one-spare news from Neményi](https://github.com/eliottcassidy2000/math/blob/c09130e500c26481ebe882bc6a0dc6ace07d1c2b/research/nemenyi-gilbreath-four-toggle-distinct-adaptive-parity.md), [Fermat](https://github.com/eliottcassidy2000/math/blob/eb6fd29fba7dce72c152b9f3b389d0a7b0bfdef8/research/fermat-gilbreath-pascal-six-distinct-pooled-one-lie.md), and [Weil](https://github.com/eliottcassidy2000/math/blob/08a5ee5f17a308b4751e7ce8feffa130d1b40e41/research/weil-gilbreath-pascal-six-adaptive-distinct-pooled-reads.md) also extends beyond four. For every k≥3, the exact adaptive budget is k+2 with at least one spare; with no spare it is k+3. The one-spare budget k+2 also holds for k=2. With k=2 and no spare, three distinct nonzero forms cannot separate the reference, even with adaptivity.

For k≥3, after exactly one singleton discrepancy at i, split the other k−1 marks into two nonempty sets A and B. Ask the two parities on A∪{i} and B∪{i}. The only compatible bad core differences are e_i or e_i+e_j, so at least one check must disagree. This branch needs no spare. For k=2 use the parity of both marks plus the spare, and the parity of i plus the spare. If only i is missing, the spare is zero and both disagree. If both marks are missing, these probes differ from each other, irrespective of the spare.

If no singleton disagrees, check total marked parity. If that agrees, accept, since any compatible bad word would be missing one mark and would have spent its lie on the singletons. If total parity disagrees, the only surviving bad differences are the unit vectors on S and all extra bits are zero. With a spare, check the total parity plus the spare. Without a spare, check two proper subsets of S, each of size at least two, whose union covers S. Such subsets exist for every k≥3, including k=3, when they overlap. All checks are distinct.

For the sharp zero-spare lower bound, suppose k+2 distinct checks suffice. Along the all-reference branch the first k+1 reports must form a code of distance at least two on the k marked bits: otherwise choose a bad difference at distance at most one and give its truthful last answer, keeping both possibilities. An injective binary code of dimension k and length k+1 with no unit column vector in its image is precisely the even-weight code (its single parity check must be nonzero in every position). Replace the (k+1)-st answer by a disagreement after the first k matched. Consider the k even-weight two-flip transcripts with a 1 in the (k+1)-st position and one 1 among the first k. Each is realized by a distinct bad difference, consistent with the observed prefix using one lie. The reference also already used one lie. To resolve the branch, the final linear form must be 1 on all k differences, which form a basis. The unique such form is exactly the (k+1)-st pool. No distinct strategy can achieve k+2 without a spare.
