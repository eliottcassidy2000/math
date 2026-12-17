# Sharp systematic four-local budgets on 24 flags, through distance 28

With the 24 direct reads retained and at most four flags per extra XOR, the exact number of reads for every 1≤d≤28 is
```
24 + 6(d-1) + max(0, ceil((d-24)/4)).
```
No check need be repeated. The optimum is **162** at distance 24 and then **169, 175, 181, 187** at distances 25 through 28. This extends the [distance-six fixture](https://github.com/eliottcassidy2000/math/blob/a656554cf35aa5cfe2a40a9b4dd999e78e79dc20/research/gilbreath-24-flags-four-local-optimal-distance-six.md) and the [distance-15 atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/94580948dd37eaadd125750058064881ed341a77/concepts/exact-vs-noisy-traces/four-local-24-flags-distance-through-fifteen.md).

## Why the step across 24 costs seven rather than six

A singleton requires d−1 extra incidences, so s extra checks need 4s≥24(d−1). The all-ones change gives 24 direct answers and a one on precisely the odd-sized extra checks. Thus for d>24 it forces d−24 odd checks; each forfeits at least one of the four available incidences. Combining bounds proves 4s≥24(d−1)+max(0,d−24), even if repeats are allowed.

For d≤24, take k=d−1 of the given nested quadruple partitions. The first five partitions are the known Euler fixture. To go above distance 24, append one mixed partition with four triples and three quadruples, then up to three more quadruple partitions. The mixed partition sees all ones four times, and one only needs one extra check to fit it. This is a local rearrangement of three tetrads into four triples. The [archived Golay six-tetrad carrier](https://github.com/eliottcassidy2000/math/blob/71a0ea052f72efbf6a997c15aa1aabfb1f3bbaeb/05-knowledge/results/pisano_figurate_golay_24_20261202/README.md) is another genuine six-by-four partition, not an equivalent code or a consequence of this result.

The verification exploits that any odd input subset already contributes at least one odd answer per partition. It enumerates the nonempty even subsets in complementary pairs: flag 23 is fixed at zero and flag 22 adjusts parity. Gray enumeration changes the parity register by two columns at a time, and the complement toggles exactly the odd-sized checks. The all-ones change is checked separately. In the pure prefix, at even k the safety bound k+1 for even subsets is automatically k+2 since total response weight is even. The next partition therefore needs no extra scan: odd subsets meet the distance k+2 automatically. Singletons attain the claimed distances. This protects the finite named Gilbreath readout, not prime ascertainment.

## Exact fixture and replay (Node.js)

```js
const base=[
[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23],
[20,10,0,5,18,9,1,14,22,17,15,3,12,11,23,4,2,16,6,21,13,19,8,7],
[4,10,19,3,5,16,13,9,17,12,2,20,22,6,0,14,7,21,1,11,15,23,8,18],
[22,2,7,18,3,11,13,6,17,0,23,9,20,14,4,8,10,16,15,1,19,5,21,12],
[8,1,22,12,18,13,0,4,2,5,15,11,3,16,7,23,9,6,20,19,21,17,10,14],
[0,11,4,13,18,12,17,10,8,1,14,2,7,19,20,23,9,16,6,5,21,22,3,15],
[23,20,17,15,0,4,19,22,14,6,2,10,16,11,9,5,12,1,18,3,8,21,13,7],
[12,17,22,11,14,21,19,20,0,13,18,1,10,6,8,3,2,9,7,4,16,15,23,5],
[18,3,17,20,6,11,13,1,0,22,10,14,12,7,19,4,16,21,9,8,15,2,23,5],
[10,12,21,6,13,18,4,17,9,3,0,11,1,16,5,19,22,15,20,23,8,14,2,7],
[16,6,0,9,17,1,18,20,14,13,23,10,12,8,19,7,4,21,22,11,2,5,15,3],
[12,19,11,23,8,10,16,6,7,17,22,1,3,18,5,0,9,13,21,15,14,2,20,4],
[21,11,6,23,14,7,18,0,15,17,10,4,2,3,19,12,5,20,9,22,16,13,1,8],
[21,10,22,17,19,12,7,11,3,0,4,5,1,9,23,2,6,8,14,16,13,18,20,15],
[8,12,11,16,21,19,10,7,18,9,1,13,3,15,14,2,4,6,5,20,23,17,22,0],
[2,8,3,4,23,10,20,6,19,13,18,12,16,21,1,5,15,14,22,7,0,17,9,11],
[3,23,11,2,17,22,5,19,14,4,18,0,13,16,10,15,20,12,6,7,1,8,9,21],
[8,14,1,15,2,9,4,11,19,16,20,6,13,22,10,7,5,12,0,3,21,23,18,17],
[4,19,13,10,14,1,7,2,23,20,0,5,6,8,12,16,11,17,3,18,22,21,9,15],
[1,23,0,12,19,17,16,7,22,20,10,14,2,5,21,13,8,9,6,15,3,4,18,11],
[3,2,0,10,22,20,16,9,5,7,11,1,13,17,12,18,6,15,21,8,19,23,14,4],
[4,20,11,9,10,18,21,7,22,6,0,16,12,13,17,3,8,19,15,2,14,5,23,1],
[21,13,14,3,9,11,6,7,18,1,15,5,10,20,17,22,19,12,0,16,2,4,23,8]
];
const tail=[
[[14,5,22],[11,15,16],[4,0,6],[13,3,2],[9,10,19,8],[21,20,12,1],[18,7,23,17]],
[[3,0,20,21],[23,7,5,12],[2,17,14,16],[15,1,6,9],[19,18,8,10],[11,13,22,4]],
[[14,22,15,2],[13,6,8,5],[18,19,23,9],[16,12,11,4],[10,21,17,1],[20,0,3,7]],
[[14,4,9,0],[7,2,22,1],[6,3,12,21],[20,11,23,16],[15,18,19,10],[8,17,13,5]]
];
const w=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;};
function audit(P){
 const k=P.length,A=Array.from({length:6},()=>new Int32Array(24)),O=new Int32Array(6),seen=new Set();let j=0;
 for(const row of P){
  if(row.flat().length!==24||new Set(row.flat()).size!==24||row.some(B=>B.length<2||B.length>4))throw Error("row");
  for(const B of row){
   const m=B.reduce((h,x)=>h|(1<<x),0);if(seen.has(m))return false;seen.add(m);
   if(B.length%2)O[j>>>5]|=1<<(j&31);
   for(const i of B)A[j>>>5][i]|=1<<(j&31);j++;
  }
 }
 const [A0,A1,A2,A3,A4,A5]=A,[o0,o1,o2,o3,o4,o5]=O;
 if(24+w(o0)+w(o1)+w(o2)+w(o3)+w(o4)+w(o5)<k+1)return false;
 let a=0,b=0,c=0,d=0,e=0,f=0,gray=0;
 for(let i=1;i<(1<<22);i++){
  const bit=i&-i,j=31-Math.clz32(bit);gray^=bit|(1<<22);
  a^=A0[j]^A0[22];b^=A1[j]^A1[22];c^=A2[j]^A2[22];d^=A3[j]^A3[22];e^=A4[j]^A4[22];f^=A5[j]^A5[22];
  const v=w(gray);
  if(v+w(a)+w(b)+w(c)+w(d)+w(e)+w(f)<k+1)return false;
  if(24-v+w(a^o0)+w(b^o1)+w(c^o2)+w(d^o3)+w(e^o4)+w(f^o5)<k+1)return false;
 }
 return true;
}
const pure=base.map(q=>Array.from({length:6},(_,i)=>q.slice(4*i,4*i+4)));
const full=pure.concat(tail);
const all=new Set();
for(const P of full){
 if(P.flat().length!==24||new Set(P.flat()).size!==24)throw Error("partition");
 for(const B of P){const m=B.reduce((s,x)=>s|(1<<x),0);if(all.has(m))throw Error("repeat");all.add(m);}
}
for(let k=2;k<=22;k+=2)if(!audit(pure.slice(0,k)))throw Error("pure "+k);
for(let k=24;k<=27;k++)if(!audit(full.slice(0,k)))throw Error("mixed "+k);
console.log("Verified distances 1 through 28");
```
