# Nine reports fail even with shared XOR gates

In the fixed seven-cell, three-bit quotient of the [Gilbreath mixed-fault observer](https://github.com/eliottcassidy2000/math/blob/a93903a5c2d2d17bccfbd54fed1e4a773d3c0e35/research/gilbreath-xor-internal-gate-fault-report-bounds.md), allow simultaneously one raw-cell flip, one internal XOR output flip, and one report flip, each optional and independently located. Keep the same quotient, and require distinct report-producing gates. The previous bounds were nine to ten for shared gates. **The exact minimum is ten.** Ten also suffice with 23 gates using shared stages, versus the earlier 25-gate independent-output construction. The 23-gate circuit has depth five; the independent 25-gate circuit still offers depth three. We do not claim 23 gates is globally minimal or treat repeated reports driven by one physical gate.

## Reduction to a triangular packing

The seven cells form disjoint quotient groups of sizes 2,2,3. Any clean cross-class difference has quotient 111, and allowing one raw fault in each competing world produces all seven nonzero quotient differences. Thus the clean encoding has rank three. Topologically order the report-producing gates. The footprint h_i of a flip at report gate i has its first nonzero coordinate at i. Let H={0,h_0,…,h_(r−1)} and U={0,e_0,…,e_(r−1)}. Any legal three-dimensional code C must satisfy
```
(C minus {0}) ∩ (H+H+U+U) = empty.
```
Even if earlier gates have other footprints, these faults alone are available. Conversely an arbitrary triangular family satisfying this test can be realized without extra footprints: write its column matrix as T=(I+A)^(-1) with A strictly lower triangular, and implement report i as the prescribed clean offset d_i plus earlier reports with coefficients from row i of A. Use a fresh private XOR tree at each stage. Faults inside that tree affect only its output until they propagate to later stages, hence have footprint h_i. A trivial one-input stage, if encountered, can add a private zero XOR to ensure a distinct producing gate. Thus the packing test is also sufficient in the unrestricted distinct-producer gate model.

## Exhaustion for nine reports

There are exactly 788,035 three-dimensional subspaces of F₂^9. Enumerate their unique reduced-row-echelon bases, pivot positions from low to high. Of these, 403,300 have minimum distance at least three (the reporting-error-only necessity). For each remaining code mark Bad=(C minus {0})+U+U. Traverse gate footprints from last report backwards. At position j try all binary h with first one at j, rejecting h∈Bad or h+g∈Bad for any footprint already selected. These rejects are exactly the required exclusions. No code survives. For audit, the search visits 1,950,142 nodes; 1,248 calls reach the final choice j=1, and none reaches j=0. Since every allowed circuit must present such a triangular family, the computation rules out arbitrary sharing in this architecture, not just chains or small gate counts.

```js
const n=9, M=1<<n, wt=x=>{let v=0;for(;x;x&=x-1)v++;return v;};
const U=[0,...Array.from({length:n},(_,j)=>1<<j)];
const E=[...new Set(U.flatMap(a=>U.map(b=>a^b)))];
const pool=Array.from({length:n},(_,j)=>
  Array.from({length:1<<(n-j-1)},(_,i)=>(1<<j)+(i<<(j+1))));
const bad=new Int32Array(M), seen=Array(n).fill(0);
let full=0, stamp=0;
function check(a,b,c){
 full++;
 const words=[a,b,c,a^b,a^c,b^c,a^b^c];
 if(words.some(w=>wt(w)<3))return;
 ++stamp;
 for(const w of words)for(const e of E)bad[w^e]=stamp;
 const H=[];
 function go(j){
   if(j<0)throw Error('nine-report witness');
   seen[j]++;
   for(const h of pool[j]){
     if(bad[h]===stamp||H.some(g=>bad[g^h]===stamp))continue;
     H.push(h);go(j-1);H.pop();
   }
 }
 go(n-1);
}
function* row(p,F){for(let s=F;;s=(s-1)&F){yield (1<<p)|s;if(!s)break;}}
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
 const piv=(1<<i)|(1<<j)|(1<<k);
 const free=p=>((M-1)^((1<<(p+1))-1))&~piv;
 for(const a of row(i,free(i)))for(const b of row(j,free(j)))
  for(const c of row(k,free(k)))check(a,b,c);
}
if(full!==788035||stamp!==403300||seen.join()!=="0,1248,94284,355680,389550,252600,205440,248040,403300")
 throw Error([full,stamp,seen]);
```

## Ten reports using 23 gates

Use four separate accumulator chains of lengths 1,3,3,3, with nine stage increments attached only to their own stage plus the tenth as below. An internal fault in any one stage flips precisely the suffix of its own chain. Number the three quotient variables A,B,C in order of their physical group sizes 2,2,3. The increment words along the four chains are
```
(A+B); (A+C, B, A); (C, B, A); (C, B, A).
```
Report each successive accumulated value, including singletons. Their code generator words in least significant position first are 583,877,1022. The exact suffix packing below verifies all faults. Compute each increment from the raw cells in an independent XOR subtree, or combine its raw cells and prior accumulator in one tree; internal edges are never reused across stages except the accumulated output. Gate counts are 3; 4+2+2; 2+2+2; 2+2+2, totaling 23. Balanced raw precomputation gives maximal depth five. This trades two gates for two extra depth levels compared with the independent depth-three circuit.

```js
const starts=[0,1,4,7], end=[1,4,7,10], H=[0], U=[0];
for(let i=0;i<10;i++)U.push(1<<i);
for(let s=0;s<4;s++)for(let i=starts[s];i<end[s];i++)
 H.push(((1<<end[s])-1)^((1<<i)-1));
const B=new Set();
for(const h of H)for(const j of H)for(const e of U)for(const f of U)B.add(h^j^e^f);
for(let q=1;q<8;q++){
 const w=[583,877,1022].reduce((x,g,i)=>x^((q>>i&1)?g:0),0);
 if(B.has(w))throw Error([q,w]);
}
```

Archive parallel: [marked Paley windings](https://github.com/eliottcassidy2000/math/blob/e0705d8b6ee8c034606aa6cffe588f5f9c103ed1/research/paley-seven-sparse-physical-edge-sharp-period-noise-banks.md) and the [Golay overlap guard](https://github.com/eliottcassidy2000/math/blob/aff5aa9b244f40c7801589e3603ec1895d9a6ff3/research/rule90-golay-overlap-parity-sharp-fixed-adaptive-phase-banks.md) price physical fault footprints before reading a quotient. The [older rooted line-graph archive](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) keeps first-hit order; here that order reduces all gate-sharing patterns to triangular footprints. This is a result about a finite Gilbreath readout, not the prime wall conjecture.
