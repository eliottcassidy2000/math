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
