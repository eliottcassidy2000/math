# A permanent parity surcharge at distance 5 mod 8

In the original lower-triangular Gilbreath rise clock, keep every pooled XOR inside raw sites 1–4 or 9–12. Allow repeat attempts. Let B(d) be the smallest fixed bank whose truthful transcript separates the four-toggle reference from every tape with at most three toggles by distance at least d. Then
```
B(8k+5) = 19k+13  (k >= 0).
```
In particular the asymptotic rate 19/8 cannot simply be rounded up in this residue class; the one-read surcharge survives every added 19-pool block.

[Neményi's weight certificate](https://github.com/eliottcassidy2000/math/blob/a72cd02a90cde43ca577476a4d472a35fa918d1a/research/nemenyi-gilbreath-separated-pascal-nineteen-for-eight.md) gives nine bad signatures with weights adding to 19, and no permitted query can hit weight greater than eight. Its d=5 and d=8 banks give the matching upper bound by concatenation.

## The missing parity relation

Write raw projected signatures as bitmasks, bit zero at site 1. Five of the weighted signatures satisfy
```
3078 XOR 4 XOR 1036 XOR 14 XOR 2048 = 0 .
```
Their respective weights are 2,2,2,2,5. Therefore each query, including any repeated query, hits an even number of these five signatures. Over a whole bank their total number of hits must be even.

At d=8k+5, the rounded bank size 19k+12 has weighted slack exactly one:
```
8(19k+12) − 19(8k+5) = 1.
```
Any hit above d on the five named signatures would cost at least two of that slack. So they must all be hit exactly d times, making their combined hit count 5d odd. This contradiction rules out the rounded bank. This is a parity obstruction on the exact marked alternatives, not an additional inequality on their single aggregate.

The [centered feedback law](https://github.com/eliottcassidy2000/math/blob/7b98f0154f5054bf4a8cc68606a7307f50390a1a/research/hadamard-gilbreath-pascal-pooled-adaptive-exact-griesmer.md) converts the result to the sharp adaptive price **27k+17+e** for 8k+4 wrong reports and e announced erasures with rereads. In particular four lies cost seventeen, twelve cost forty-four. No distinct-bank claim follows. The all-k rounding status for residues 1 and 2 is not settled here.

## Replay of the small obstruction

```js
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const P=x=>{let y=0;for(let i=0;i<12;i++)for(let j=i;;j=(j-1)&i){
 y^=(x>>>j&1)<<i;if(j===0)break;
}return y;};
const F=new Set(Array.from({length:4096},(_,x)=>x).filter(x=>pc(x)<=3).map(x=>P(x^2062)&3855));
const X=[[2,2],[3078,2],[4,2],[1036,2],[8,2],[522,1],[2570,1],[14,2],[2048,5]];
const C=[3078,4,1036,14,2048];
const Q=Array.from({length:15},(_,i)=>i+1).flatMap(i=>[i,i<<8]);
const B5=[14,3,3584,11,15,9,2816,6,2048,2816,3328,4,12];
const B8=[2,5,7,2048,2048,9,11,2816,2816,12,3072,3072,14,15,15,15,15,3840,3840];
const hit=(q,x)=>pc(q&x)&1;
if(F.size!==93||F.has(0)||X.some(([x])=>!F.has(x))||
 X.reduce((s,[,w])=>s+w,0)!==19||Q.some(q=>X.reduce((s,[x,w])=>s+w*hit(q,x),0)>8) ||
 C.reduce((a,x)=>a^x,0)||C.some(x=>!X.some(([y,w])=>x===y&&w>=2)))throw Error("dual");
for(const [B,d,n] of [[B5,5,13],[B8,8,19]])
 if(B.length!==n||B.some(q=>!Q.includes(q))||[...F].some(x=>B.reduce((s,q)=>s+hit(q,x),0)<d))
  throw Error("primal "+d);
```

## Archive transfer

- [Dyadic slack path packing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/dyadic-slack-path-packing.md): exact equality needs the marked support of an available slack slot, not just the sum of slack. Here one spare unit can affect only weight-one rows and all five rows of the parity relation have weight at least two.
- [Tight raw Pascal seam](https://github.com/eliottcassidy2000/math/blob/2f64cdb2c920ba7cc4373d02506334ae6fc93f84/research/cauchy-gilbreath-two-lies-separated-windows-ten-distinct.md): the same projected tape produces a terminal-only rival and a joint parity circuit; preserving one does not recover the other's cost obstruction.
- [Marked Hadamard row decks](https://github.com/ascendnoosphere/Stuff/blob/80eba2dbf934d773e6c0e06b559bfb1aab9b7b06/Dec11/RowDeck.tex#L196-L370): a complement relation can prevent a completion even when the small marginals fit. Here the exact binary relation forbids saturating five individually feasible distances. The Hadamard problem itself is not reduced to this Pascal diagnostic.
