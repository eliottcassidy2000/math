# Trusted seed gaps have an exact price in a uniform marked-fold menu

**Exact mixed-precision query count for strictly compared synthetic tapes.** Fix fold depth n≥2, so there are n+1 seed entries and n+2 prefix addresses. Every comparison sign is supplied. A queried contiguous sum returned modulo 2^p costs p bits. Some seed intervals are supplied free at full precision 2^K, the target modulus; there is no noise here. Their residues are given, not fixed integer magnitudes. All report addresses are available. The optimum below works for every strict sign sector and every compatible vector of supplied residues.

Put all free intervals in a graph F, using their two prefix endpoints as edges. Let c be its number of connected components. Let η=1 if one of those components contains both even and odd addresses, and 0 otherwise. Label prefix address i by the parity of the binomial coefficient (n+1 choose i). Let o be the number of free components with odd total label, counting each label once.

For K=1 the exact paid digit budget is o/2. For K≥2 the exact budget is
```
(K−2)(c−1) + (c−2+η) + o/2.
```
Thus a free edge can cancel a pair of highest-precision charges, and a parity-crossing free edge changes the second tier's target from two trees to one. Neither effect is captured by subtracting the number of supplied intervals from the old price.

## Proof

Use the [mixed-precision endpoint criterion](https://github.com/eliottcassidy2000/math/blob/2aff4adfd90a40e173951b552d6208e0449c9348/research/gilbreath-staggered-overlap-mixed-precision-endpoint-criterion.md) and the [uniform marked hierarchy](https://github.com/eliottcassidy2000/math/blob/a32eda3d7afe3bddfe01039f990779e71c64b0e6/research/gilbreath-uniform-marked-exact-mixed-precision-budget.md). At report precision K, the graph must balance the Lucas labels on each component. At precision K−1 (if present), even addresses must be connected to each other and odd addresses must be connected to each other. At precision at most K−2, the retained graph must be connected. In each case include the trusted graph F. This criterion is exact even with the specified modular side information: all residue vectors satisfying the supplied interval congruences can be realized in every given strict sector by scaling a positive strict realization by a sufficiently large multiple of 2^K and adding the desired bounded residue representatives. The uniform cut witness is therefore still physical as a synthetic tape, not just a free-register artifact.

Write E_p for the set of paid reports supplying at least p bits. To balance o odd free components needs at least o/2 connections: each final component must contain an even number of these components, and connecting r distinct ones costs at least r−1 edges. At the next threshold, if η=1, joining both parity classes necessarily connects the whole graph, so at least c−1 paid edges have p≥K−1. If η=0, at least c−2 suffice as a lower bound since at most two components can remain. For each lower tier a connected graph needs at least c−1 paid edges at that precision or better. Summing these inequalities over p proves the lower bound; each reported bit is counted exactly once.

For attainment first pair the odd components, using one report at precision K per pair. If η=0, pair within each parity. That is possible because the Lucas labels have even sum separately on the two prefix parities for n≥2: if n+1 is even there are an even number and all are even addresses; if n+1 is odd each parity sees half of the 2^popcount(n+1) labels, and this half is even. The pairings form a forest on contracted free components. Extend it to the necessary parity connections using reports at precision K−1. This adds no redundant edge: with η=0 it finishes the two parity trees, and with η=1 the two parity connections together finish a connected contracted tree. If K≥3 and a cross-parity connection is still needed, make it at precision K−2. Reusing those reports at all lower levels attains every lower bound simultaneously.

## The marked first prime gap

At depth 64, the Lucas addresses are 0,1,64,65. With precision K=3 and no free interval the cost is 131 bits. Supply the first seed entry modulo 8, so its endpoints 0 and 1 are identified, and the exact cost in the **modular side-information model** is 129: 64 first digits, 64 second digits and one third digit. An actual exact first gap provides at least that information; the result gives 129 as a sufficient budget when only its value is fixed, not a lower bound for that smaller class. In the prime-parity normalization, subtract the known seed parities and divide by 2 before making the report; then the same 129 paid quotient digits suffice for the original mod-16 marked fold with the exact first gap supplied. It is a local integer-residue decoder, not a height estimate for consecutive primes.

## Archive ledger

- [Residue-tree precision](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) separates an already supplied digit from precision that must actually be bought. Here the trusted addresses are contracted before assigning each third digit; occupancy counts are not transported.
- [Hadamard row-deck complement](https://github.com/ascendnoosphere/Stuff/blob/80eba2dbf934d773e6c0e06b559bfb1aab9b7b06/Dec11/RowDeck.tex#L196-L370) motivated checking the surviving ambiguity after incorporating each trusted read. Here the ambiguity is a component shift, not a unitary-completion gauge.
- [The repunit quartet's CRT columns](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/prime_quartet_27_41_marked_1009_repunit_20261208.md) distinguish the place, the residue, and the required order. Here one marked graph is filtered by precision before gluing; a shared odd component does not identify an integer wall.

## Replay of all singleton-side-information layouts through depth nine

```js
function replay(n,K,mask) {
  const V=n+2, base=Array.from({length:V},(_,i)=>i),F=(a,i)=>a[i]===i?i:a[i]=F(a,a[i]);
  const join=(a,i,j)=>{i=F(a,i);j=F(a,j);if(i===j)return false;a[j]=i;return true;};
  for(let i=0;i<V-1;i++)if(mask>>i&1)join(base,i,i+1);
  const q=new Map;
  for(let i=0;i<V;i++)if((i&(n+1))===i){const k=F(base,i);q.set(k,(q.get(k)||0)^1);}
  const c=new Set(base.map((_,i)=>F(base,i))).size, mixed=+base.some((_,i)=>i%2!==F(base,i)%2);
  const odd=[...q].filter(([,v])=>v).map(([i])=>i);
  const a=base.slice(),tiers=Array(K+1).fill(0);
  const pair=(group)=>{for(let j=0;j<group.length;j+=2){if(!join(a,group[j],group[j+1]))throw Error('pair');tiers[K]++;}};
  if(mixed)pair(odd);else for(let e=0;e<2;e++)pair(odd.filter(i=>i%2===e));
  if(K>=2)for(let i=0;i+2<V;i++)if(join(a,i,i+2))tiers[K-1]++;
  if(K>=3)for(let i=0;i+1<V;i++)if(join(a,i,i+1))tiers[K-2]++;
  const paid=tiers.reduce((s,k,i)=>s+i*k,0);
  const expected=odd.length/2+(K<2?0:c-2+mixed)+(K<3?0:(K-2)*(c-1));
  if(paid!==expected)throw Error([n,K,mask,paid,expected]);
}
let count=0;
for(let n=2;n<=9;n++)for(let K=1;K<=6;K++)for(let m=0;m<1<<(n+1);m++){replay(n,K,m);count++;}
if(count!==12240)throw Error(count);
```
