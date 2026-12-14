# First-hot time is a different readout on cap-14 ternary shapes

The [first-front theorem](https://github.com/eliottcassidy2000/math/blob/c06b227324a5d80d703b2a1b9150e4f5e68cfa18/research/gilbreath_mixed_ternary_first_hot_entry_and_cold_prefix_20261214.md) turns the first hot index j of a mixed strip's second row into the first arrival time at the **chosen interior** left edge, depth j+2. The [cap-14 deepest parity blocks](https://github.com/eliottcassidy2000/math/blob/f8f11a8a0a881a9be6399adcaabb5c44816fc4f1/research/heraclitus_gilbreath_cap14_mixed_bit_single_erasure_20261214.md) previously priced shape recovery; the [suffix-decision code](https://github.com/eliottcassidy2000/abstract-structures/blob/a7ebfb6a178923f1e0c09e521a1e1ceda29bfe2b/cards/marked-ray-escape/gilbreath-suffix-decision-mixed-bit-erasure-checksum.md) prices a different function. We price **j**, not the last height, a successor flag, or the whole shape.

There is an exact parity reason to expect the target to be cheaper. Full gap cap 14 gives half-gap second row h≤6. Here the full second-row residue is 2 mod 3, so h∈{1,4} and k=(h−1)/3 is binary. Thus the whole deeper integer strip from depth 3 onward is **exactly 3 times the binary Rule 90 update of k**. Moreover k_i=1−(h_i mod 2), and h_i mod 2 is the first XOR difference of the half-gap parity tape. At depths beyond 2 the global complement disappears under one more XOR. In the other mixed mode the analogous formula uses h∈{2,5} and the affine offset 2. This works precisely while the cap permits at most two representatives in the fixed residue class; it does not extend to an arbitrary unbounded real prime tape. A few deep parity slots need not retain the address of the first hot cell.

Tag a tap by 3i+b on half-gap i, bit b. Assume the deepest parity block is trusted, the erased raw-bit index, if any, is known to the checksum encoder, and the checksum is **one XOR bit fixed by that index**, independent of the input word. The decoder knows the index. The exact results are:

| Admissible input labels | Distinct shapes | Doubletons where first-hot index differs | Minimum taps for one XOR, no erasure | Minimum taps for one XOR, one bit erasure |
|---:|---:|---:|---:|---:|
| 57 (row 44, offset 1, 10 parity slots) | 200 | 11 | 1 | 4 |
| 58 (row 44, offset 3, 7 parity slots) | 72 | 7 | 2 | 4 |

For 57 labels the unique single tap is 1. The protected support {0,1,2,3} uses tap 1 whenever it survives and XORs {0,2,3} otherwise. For 58 labels, two disjoint XOR witnesses are {0,3} and {4,9}; either one works without an erasure, and one survives any single bit erasure. A whole-gap erasure is impossible for this target at **both** sizes, even with all raw gaps supplied otherwise: a differing-first-hot pair changes only taps {0,1} (one gap) at 57 labels, and another only {3,4} (one gap) at 58 labels. This is the opposite of the [58-label tip-only certificate](https://github.com/eliottcassidy2000/math/blob/713e562cacf891967b034c5b78d1d621b3858f9f/research/gilbreath_cap14_tip_only_mixed_bit_erasure_20261214.md), which survives a whole-gap loss.

For the minima, put a coordinate on every differing-target collision and assign to each raw tap the vector of collisions it splits. After each possible erasure, their remaining vectors must span the all-one vector: it is exactly the syndrome of a successful XOR. The same two-bit collision masks force both of their taps to belong to any protected support. Exhaust the single possible additional tap to exclude every three-tap support. No identifications of actual consecutive primes are required; the finite admissible shape classes are the input model.

## Replay

Run the function `shapes()` and its setup, stopping before the first `const S=shapes()`, from the [pinned admissible-word enumerator](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js). Append:

```js
const S=shapes();
for(const [n,k,d,j,forced,T,want] of [
 [57,10,44,1,[0,1],[0,1,2,3],11],
 [58,7,44,3,[3,4],[0,3,4,9],7]
]){
 const H=S[n].map(w=>w.slice(1).map((v,i)=>(v-w[i])/2));
 const t=H.map(x=>x.findIndex((v,i)=>i+1<x.length&&Math.abs(v-x[i+1])>1));
 const F=new Map();H.forEach((x,u)=>{
  let b=x.map(v=>v&1);for(let i=0;i<d;i++)b=b.slice(1).map((v,j)=>v^b[j]);
  const key=b.slice(j,j+k).join('');if(!F.has(key))F.set(key,[]);F.get(key).push(u);
 });
 if([...F.values()].some(w=>w.length>2)||t.some(j=>j<0))throw Error("cohort");
 const E=[...F.values()].filter(w=>w.length===2&&t[w[0]]!==t[w[1]]);
 const X=H.map(x=>x.flatMap(v=>[v&1,v>>1&1,v>>2&1]));
 const M=X[0].map((_,i)=>E.reduce((m,[u,v],j)=>m|((X[u][i]^X[v][i])<<j),0));
 const A=(1<<E.length)-1;
 function pass(T,drop=-1){
   let s=new Set([0]);for(const i of T)if(i!==drop)for(const v of [...s])s.add(v^M[i]);return s.has(A);
 }
 if(E.length!==want||!E.some(([u,v])=>X[u].flatMap((x,i)=>x===X[v][i]?[]:[i]).join()===forced.join()))
  throw Error("force");
 const single=M.flatMap((x,i)=>x===A?[i]:[]);
 if(single.join()!==(n===57?'1':'')||(n===58&&!pass([0,3])))throw Error("clean");
 for(let i=0;i<M.length;i++)if(!forced.includes(i)){
  const U=forced.concat(i);
  if(U.every(e=>pass(U,e)))throw Error("three");
 }
 if(!T.every(e=>pass(T,e)))throw Error("four");
 console.log({n,shapes:H.length,conflicts:E.length,single,T,protectsOneBit:true});
}
```
