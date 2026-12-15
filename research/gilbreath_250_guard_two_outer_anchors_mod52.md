# The 250-gap guard from two outer labels

**Exact finite result.** Index labels relative to the right endpoint 387096383 of the donor (387096133, 387096383) identified by [Neményi](https://github.com/eliottcassidy2000/math/blob/2c77772c5328742000581afeee8da3bc36cf1c71/research/nemenyi_gilbreath_30m_exact_cap_entry_and_250_gap_intermediate_break.md). Keep the ordered residues of offsets −10…+235 mod 52, the exact outer labels 387096007 and 387101047, and exclude multiples of 3 and 5. Require strict order but do not require internal labels to be prime. Neither label of the donor is pinned. Use original units and the prime row at depth zero.

| Marked raw gap | Admissible lifts | Depth-229 row |
|---:|---:|---|
| 42 | 504 | cold |
| 94 | 216 | cold |
| 198 | 48 | cold |
| 250 | 24 | actual |

There are only two depth-229 rows on endpoints +219…+235, and the full strip already has only two rows at depth 159 (three at depth 158). The cold row has no entry above 2. The other row equals the actual prime row at depth 229 and reproduces every hot cell of the guarded cluster through the last one (height 6 at +224, depth 234). There are no hot cells in either lift class at depth 235. Consequently **all 81 of Heraclitus's 12-cell returns from depth 229 and all 91 of the 11-cell returns from depth 230** work on this strip without any additional check. [Guard recurrence and larger actual-prime scan](https://github.com/eliottcassidy2000/math/blob/9384a29b1197bcf427e8eebbafcd1ccb4e23cde3/research/heraclitus_gilbreath_248_endpoint_checksum_and_250_guard_frontier_20261215.md). The full actual-prime scan and this finite raw-lift result have different scopes.

If exact row recovery is needed, one bit, “is the marked gap greater than 198?”, is necessary and sufficient; it keeps precisely the 24 warm lifts. For a residue-only read of the single normalized gap difference (250−gap)/52, modulus 5 is sharp: the possible values are 0,1,3,4, and zero collides with a cold value at moduli 2,3,4. Mod 64 with the same two outer anchors and the same wheel also works: 416 lifts, 32 warm. There is no claim that 52 is the smallest possible raw modulus.

**Method transfers, but the modulus need not.** The [282-gap two-anchor split](https://github.com/eliottcassidy2000/math/blob/9cf097b58dd6950a391ea19310e0d682e0ab29fd/research/gilbreath_282_guard_two_anchor_arithmetic_fiber_20261215.md) suggests testing the guard before forcing exact reconstruction. The atlas's [dyadic spike rigidity](https://github.com/eliottcassidy2000/abstract-structures/commit/26e3aeedb75c4063f2fb034f9d5d3c43e3ea1369) suggests looking for early coalescence of residue-lift differences; here the last merger is checked directly, not by claiming that spike lemma applies. The unrelated [Nim deletion bank](https://github.com/eliottcassidy2000/math/commit/9583755d58cebdd62cb8a9e04e63c54ce563c5a2) suggests separating decision and reconstruction, the [Moore voltage exclusion](https://github.com/eliottcassidy2000/math/commit/12dabd9b50a299552209c8462abd4d130855a77c) suggests classifying the bad branch before shrinking the read, and the [opposite frieze shears](https://github.com/eliottcassidy2000/math/commit/6a171d4d8f50a4ee9f331c19e69eb652eaee34c3) suggest testing what the two endpoints say jointly. None of these is a mathematical identification with the prime row.

## Replay (Node.js)

Trial division recovers the residue word, then only the two outer actual labels and residues feed the raw-lift enumeration. For each coordinate enumerate its complete arithmetic progression in the open span, apply the two wheel checks, and prune only choices without a strictly increasing suffix. Unpruned choices are all folded from the raw row; no cold bound is assumed.

```js
const A=require('node:assert/strict');
const P=387096383, L=-10, R=235, low=387096007, high=387101047;
function prime(n){if(n<2)return false;if(n%2===0)return n===2;for(let k=3;k*k<=n;k+=2)if(n%k===0)return false;return true;}
const raw=[];for(let z=low;z<=high;z+=2)if(prime(z))raw.push(z);
A.equal(raw.length,R-L+1);A.equal(raw[-L],P);A.equal(P-raw[-L-1],250);
const step=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
function bank(m){
 const c=raw.map((v,i)=>{if(!i||i===raw.length-1)return [v];const s=[];for(let x=low+(v-low)%m;x<high;x+=m)if(x>low&&x%3&&x%5)s.push(x);return s;});
 const can=[];can[c.length-1]=[true];
 for(let i=c.length-2;i>=0;i--)can[i]=c[i].map(v=>c[i+1].some((x,j)=>x>v&&can[i+1][j]));
 const z=[], lifts=[];
 function go(i){if(i===c.length){lifts.push(z.slice());return;} c[i].forEach((v,j)=>{if(can[i][j]&&(!i||v>z[i-1])){z[i]=v;go(i+1);}});}
 go(0);return lifts;
}
const hot=new Map([[229,[[224,10],[228,6]]],[230,[[224,10],[225,10],[229,6]]],[231,[[224,8],[226,8]]],[232,[[224,6],[225,8],[226,8],[227,6]]],[233,[[224,6]]],[234,[[224,6]]],[235,[]]]);
const warm=[0,4,2,2,0,10,0,2,2,6,0,2,2,2,2,0,2], cold=[0,0,2,2,0,2,0,2,2,2,0,2,2,2,2,0,2];
for(const [m,expected,merge] of [[52,{42:504,94:216,198:48,250:24},159],[64,{58:224,122:64,186:96,250:32},null]]){
 const lifts=bank(m), counts={}, at=new Map();
 for(const z of lifts){
  const g=z[-L]-z[-L-1];counts[g]=(counts[g]??0)+1;
  let a=z;
  for(let d=1;d<=235;d++){
   a=step(a);
   if(m===52&&[158,159].includes(d)){if(!at.has(d))at.set(d,new Set());at.get(d).add(a.join(','));}
   if(d===229)A.deepEqual(a,g===250?warm:cold);
   if(d>=229)A.deepEqual(a.flatMap((v,i)=>v>4?[[L+d+i,v]]:[]),g===250?hot.get(d):[]);
  }
 }
 A.deepEqual(counts,expected);
 if(merge){A.equal(at.get(merge-1).size,3);A.equal(at.get(merge).size,2);}
 console.log(m,counts);
}
```
