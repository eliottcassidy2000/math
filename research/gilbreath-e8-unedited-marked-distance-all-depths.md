# The unedited 28-read E8 bank already has marked distance 13

**PROVED by an exact order-four census and integer triangle identity.** The [six-edit certificate](https://github.com/eliottcassidy2000/math/blob/11fbf67da6ade54489af577efb5d4da37ccca4d9/research/gilbreath-e8-marked-readout-all-two-adic-depths.md) guarantees minimum 13 on every primitive input modulo four, including pure nuisance inputs. Keep that bound for that stronger target. If only the marked coordinate has to be distinguished, no edits are necessary at any dyadic depth for the same displayed 0/1 matrix.

Label the seven even-subset positions 1,...,7 and put nuisance coordinate 7 equal to zero. The 28 rows correspond to subsets of size two (marked bit 1) and size six (marked bit 0). For every triangle i,j,7, the three edge forms satisfy the **integer** identity
`
 L_(i7) + L_(j7) − L_(ij) = x_mark.
`
Thus the three cannot all vanish at full precision when the mark is nonzero. Merely knowing the mark vanished modulo four would not suffice.

For a difference with nonzero marked coordinate, remove the common 2-adic valuation. If its remaining precision is one, the marked binary packet already gives weight at least 13. Otherwise reduce the primitive difference modulo four. Every case has at least 13 nonzero reports except the following 42 cases, all of weight exactly 12 and all with mark zero modulo four:
- one nonzero nuisance coordinate, equal to 1 or −1 (12 cases);
- two nonzero nuisance coordinates, equal to 1 and −1 (30 cases).

Choose two zero nuisance coordinates i,j in any exceptional reduction. All three edges of i,j,7 were zero at order four, so the integer triangle identity supplies at least one additional report at full precision. The 12 reports already nonzero modulo four cannot be lost. Top-bit marked rivals of binary weight 13 give equality.

The exceptional cases remain genuine failures of full recovery at distance 13: a pure nuisance unit still has weight 12. The triangle test is repairing the *target*, not the nuisance floor.

## Exact weight-12 census at every depth

At remaining precision a>=2, weight 12 forces all rows that vanished modulo four to keep vanishing. In the exceptional class, use the triangle on two free nuisance positions and position 7 to force the mark to zero. Then the edge from each free position to position 7 forces that nuisance coordinate to zero. In the two-live case the edge joining the two live positions also vanished modulo four, so their full-precision sum is zero. Conversely every odd scalar times one of the six unit directions or fifteen difference directions has exactly 12 nonzero rows: every entry on either direction is 0 or ±1, and the support agrees with its order-four projection. There are exactly 21·2^(a−1) primitive weight-12 differences at precision a>=2.

At remaining precision one there are 28 weight-12 binary directions, all pure nuisance: the weights of their six-bit masks are 1, 2, 5, 6 with multiplicities 6, 15, 6, 1 respectively (augment the binary loop below to count these four shapes). Thus for the full order-2^s bank, allowing a common power of two, the weight-12 count is exactly **21·2^s−14**. Seven binary directions are genuinely top-bit-only, while the 21 unit and difference directions persist. This refines the independently obtained [zero-edit marked lift](https://github.com/eliottcassidy2000/abstract-structures/blob/cf9e52e7843120c769b1808b9f52f72409892f16/abstract-concepts/kummer-e8-canonical-zero-edit-marked-lift.md).

## Exact replay

```js
const A=[];
for(let b=0;b<64;b++){
  const u=Array.from({length:6},(_,i)=>(b>>i)&1);
  const k=u.reduce((s,v)=>s+v,0), w=k+(k&1);
  if(w===2||w===6)A.push([w===2?1:0,...u]);
}
let primitive=0, bad=0, one=0, two=0, binary=28;
for(let n=0;n<4**7;n++){
  const x=Array.from({length:7},(_,i)=>(n>>(2*i))&3);
  if(x[0]===2 && x.every(v=>!(v&1)))
    binary=Math.min(binary,A.filter(a=>a.reduce((s,v,i)=>s+v*x[i],0)%4).length);
  if(!x.some(v=>v&1))continue;
  primitive++;
  const w=A.filter(a=>a.reduce((s,v,i)=>s+v*x[i],0)%4).length;
  if(w>=13)continue;
  bad++;
  const live=x.slice(1).filter(Boolean).sort().join(",");
  if(w!==12||x[0]!==0)throw Error("wrong weight or mark");
  if(live==="1"||live==="3")one++;
  else if(live==="1,3")two++;
  else throw Error("wrong exceptional shape");
}
if([primitive,bad,one,two,binary].join()!=="16256,42,12,30,13")throw Error("census");
```

As in the six-edit note, all rows are permitted on seven distinct odd rational support primes at each dyadic order, with independent auxiliary selections by the cited Kummer classification. The mark-only guarantee is for that auxiliary wheel register. It supplies no prime-gap estimate.
