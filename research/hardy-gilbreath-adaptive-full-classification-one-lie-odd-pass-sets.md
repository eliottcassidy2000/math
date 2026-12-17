# Odd pass sets need exactly two extra adaptive XOR reads for one wrong answer

[Parmenides's 18-toll plateau](https://github.com/eliottcassidy2000/math/blob/a52cad3bf788624c0edc6489e779e94a597efd61/research/gilbreath-five-bit-reverse-budgets-six-million-repair-jumps.md) has 24 named candidate flags and 441 passing assignments. It costs 24 noiseless adaptive XOR reads or 29 fixed XOR reads to classify every repair with one wrong answer. In contrast, [the one-target adaptive handoff](https://github.com/eliottcassidy2000/math/blob/437b0c6ccb813f82092d06d07fc864cb01c360d3/research/fermat-gilbreath-eleven-toll-adaptive-parity-hypergraph-law.md) is required to protect only the actual all-one tape from invalid tapes. This note gives the full-classification adaptive answer.

**Theorem.** For a Boolean predicate on n≥1 bits with an odd number of passing assignments, exact adaptive XOR classification with at most one wrong answer and e erasures takes **n+2+e queries in the worst case**. A physical XOR may be queried again. The construction is valid for every Boolean predicate; odd cardinality is needed only for the lower bound. With no erasures, for n≥4 and no repeated physical XORs, the answer lies between n+2 and n+3.

**Independent parallel proof.** [Parmenides's adaptive-star note](https://github.com/eliottcassidy2000/abstract-structures/blob/78b5ac677e23baec6c59ebc565ddab07fc205b7e/research/gilbreath-full-classification-one-lie-adaptive-star.md), shared while this note was being prepared, independently gives the one-lie, no-erasure theorem and applies it to the 24-flag menu. The erasure extension and no-reread upper bound here are separate.

## Upper bound: classify the radius-one candidates without decoding them

Read all n coordinates (call the received word y) and their global parity. Repeat any erased query until it is answered. If the parity agrees, one wrong reply cannot have occurred and the answer is f(y). If it disagrees, the wrong answer has already been spent and x lies in
```
{y, y+e₁, …, y+eₙ}.
```
Compile the query q whose i-th coefficient is f(y+eᵢ)⊕f(y). One honest answer now gives
```
f(x) = f(y) ⊕ q·x ⊕ q·y .
```
The correction uses an affine function only on the named candidate set. It does not assert that f itself is affine or recover which read was wrong. A zero correction needs no query.

With no erasures and no rereads, if the correction was already asked, split it as t⊕(t⊕q), with both vectors still unread and nonzero. Exclude the n unit vectors, the parity vector, zero, and their q-translates. This removes at most 2(n+2) possibilities, fewer than 2^n for n≥4. The two new answers are honest and give the same correction. No fan-in restriction is asserted.

## Lower bound: the last query on an odd branch

An adversary can always erase the first e queries, leaving the original experiment unchanged. Now follow an honest-response path on which the number of passing inputs consistent with the prefix is odd. Each query splits the current affine fiber into two subfamilies, so at least one has odd passing count. A terminating all-good fiber must be a singleton, since any positive-dimensional affine fiber has even cardinality; an all-bad fiber cannot contain an odd number of passing inputs.

Immediately before the first rank-n query on this path, the fiber contains two inputs x and z, exactly one of them passing. The query comes at read n or later and distinguishes x from z. Start down the branch using z's honest answer to that query. This branch is also possible for x if it spends its one lie there; z has spent no lie. If only one additional query were available, z could give the answer x would give honestly. No valid output on that resulting transcript distinguishes the two. Therefore this branch takes at least two more queries. Adding the e erased queries proves the bound.

## Finite Gilbreath read budgets

| Finite named repair model | Candidate flags | Fixed full classifier, one wrong | Adaptive full classifier, one wrong |
|---|---:|---:|---:|
| [Five-million menu](https://github.com/eliottcassidy2000/math/blob/7cfd1f52cfea8e45a2a792be1a08bad236a144df/research/hardy-gilbreath-six-toll-full-classification-fault-budget.md) | 7 | 11 | **9** |
| [6,532,073 menu](https://github.com/eliottcassidy2000/math/blob/437b0c6ccb813f82092d06d07fc864cb01c360d3/research/fermat-gilbreath-eleven-toll-adaptive-parity-hypergraph-law.md) | 15 | 20 | **17** |
| [Fourteen-toll plateau](https://github.com/eliottcassidy2000/math/blob/38a05d1c56f29ace3670d628f480f4814f8e860f/research/heraclitus-gilbreath-disjoint-toll-blocks-fault-budgets.md) | 18 | 23 | **20** |
| [Through 6,553,903](https://github.com/eliottcassidy2000/math/blob/a52cad3bf788624c0edc6489e779e94a597efd61/research/gilbreath-five-bit-reverse-budgets-six-million-repair-jumps.md) | 24 | 29 | **26** |

Odd passing cardinality holds because each finite menu is compulsory flags plus disjoint OR groups, and every nonempty OR on r flags has 2^r−1 passing patterns. Thus one wrong reply plus one erasure costs 27 adaptive queries on the 24-flag menu (rereads allowed). The same general theorem applies independently to the [marked dyadic-edge ascent predicates with odd passing counts](https://github.com/eliottcassidy2000/math/blob/646de6cffa1efb3b6191d9b80cc608b85eb7618b/research/gilbreath-dyadic-edge-ascent-parity-read-lower-bound.md); a length-16 edge with known equal endpoints has n=15 free bits and thus costs 17 queries. These are proof-checking read budgets, not a computation of the raw prime wall or the entering half-slack.

## Exact replay
```js
const checked=(()=>{
const parity=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
function evaluate(x,n,f,wrong=-1,erase=[],fresh=false){
 const all=(1<<n)-1,used=new Set();let reads=0;
 function read(q){
  if(fresh&&!q||fresh&&used.has(q))throw Error("repeat");
  used.add(q);let v;
  do{const i=reads++;if(!erase.includes(i))v=parity(q&x)^(i===wrong);}while(v===undefined);
  return v;
 }
 let y=0;for(let i=0;i<n;i++)y|=read(1<<i)<<i;
 let a=f(y);
 if(read(all)===parity(y))return [a,reads];
 let q=0;for(let i=0;i<n;i++)q|=(a^f(y^(1<<i)))<<i;
 if(!q)return [a,reads];
 if(!fresh||!used.has(q))return [a^read(q)^parity(q&y),reads];
 for(let t=1;t<=all;t++)if(t!==q&&!used.has(t)&&!used.has(t^q))
  return [a^read(t)^read(t^q)^parity(q&y),reads];
 throw Error("no split");
}
let checks=0;
function run(n,f,x,fresh){
 const es=fresh?[[]]:[[],[0],[n+1],[1,n+2]];
 for(let erase of es)for(let wrong=-1;wrong<=n+3+erase.length;wrong++){
  const [v,r]=evaluate(x,n,f,wrong,erase,fresh);
  if(v!==f(x)||r>n+(fresh?3:2)+erase.length)throw Error("incorrect");
  checks++;
 }
}
for(let n=1;n<=3;n++)for(let table=0;table<1<<(1<<n);table++)
 for(let x=0;x<1<<n;x++)run(n,w=>table>>w&1,x,false);
for(let x=0;x<128;x++){
 const f=w=>+((w&31)===31&&(w&96)!==0);
 run(7,f,x,false);run(7,f,x,true);
}
const f24=w=>+((w&16383)===16383&&(w&49152)!==0&&
 (w&458752)!==0&&(w&1572864)!==0&&(w&14680064)!==0);
let seed=1737;
for(let i=0;i<1200;i++){
 seed=(Math.imul(seed,1664525)+1013904223)>>>0;
 const x=(seed&16777215)|(i%2?16383:0);
 run(24,f24,x,false);run(24,f24,x,true);
}
return checks;
})();
if(checked!==262992)throw Error("case count");
console.log(checked);
```
