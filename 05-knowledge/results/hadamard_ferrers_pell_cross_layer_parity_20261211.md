# A physical cross-layer parity in the signed Pell fiber

In the [systematic Pell decoder](https://github.com/eliottcassidy2000/math/blob/32b02672e6face6c1c9683b4e8298a63a271e3f4/05-knowledge/results/hadamard_ferrers_pell_fixed_systematic_probes_20261211.md) each of the k orientation bits has a raw apex comparison and a complementary mirrored comparison. There is also a cross-layer parity, not just separate coordinate copies.

For every k≥4, the middle-word coefficient at zero-based offset 30 is orientation bit 2 XOR orientation bit 4. Offset 37 gives its complement. This is independent of every other choice and uses only one physical comparison for each check.

To prove the identity, b_0 through b_4 are 1,3,7,17,41. At degrees 30 and 37 the top interval S_(b_k) contributes exactly the unlimited cumulative sum: b_k≥41. Every factor of index ≥5 has its first nonconstant term at degree at least 41, so only four factors contribute. For any given orientation mask, let c(0)=1 and c(q)=0 for q≠0, and for i=1,...,4 replace c(q) by c(q)−c(q−a_i)+c(q−b_i) for 0≤q≤37. Sum up to the queried degree. The two resulting truth tables, in binary-mask order 0 through 15 with orientation 1 as the least significant bit, are

    degree 30: 0011001111001100
    degree 37: 1100110000110011

These are a finite polynomial identity, which then applies at every depth by the cutoff above.

**One-fault detection in 2k−1 distinct physical comparisons.** Read k systematic bits, the k−2 mirrored bits for all except 2 and 4, and the parity comparison at offset 30. A single incorrect systematic answer for bits 2 or 4 violates the parity; a single incorrect systematic or mirror answer anywhere else violates its own mirror check; an incorrect parity answer also fails. All locations are distinct: 30 is not a Pell probe offset and is in the lower half at every k≥4. This is a detection scheme, not a claim of optimality or correction under faults. The important distinction is that a cross-layer XOR survives the same signed packing that keeps the two-clone response fixed.

```js
const assert=require("node:assert/strict");
const b=[1,3,7,17,41], out=[[],[]];
for(let mask=0;mask<16;mask++){
 let c=Array(38).fill(0);c[0]=1;
 for(let i=1;i<=4;i++){
   const a=(mask>>(i-1)&1)?b[i]-b[i-1]:b[i-1], d=b[i];
   c=c.map((v,q)=>v-(q>=a?c[q-a]:0)+(q>=d?c[q-d]:0));
 }
 const bit=(mask>>1&1)^(mask>>3&1);
 [30,37].forEach((n,j)=>{
   const value=c.slice(0,n+1).reduce((u,v)=>u+v,0);
   assert.equal(value,bit^j);out[j].push(value);
 });
}
console.log(out.map(x=>x.join("")));
```
