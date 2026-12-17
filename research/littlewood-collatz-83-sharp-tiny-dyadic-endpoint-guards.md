# The width-83 endpoint screen can use two to six bits on the two residual prefixes

Keep **both** late carry gates (mod 131071 and 51199) from the [published width-83 residual analysis](https://github.com/eliottcassidy2000/math/blob/a4a0c061fccbb25abf0cb7847b9798777427240a/research/collatz-fixed-83-residual-sharp-prime-and-dyadic-carry-prefilter.md#fewer-dyadic-exponent-bits-and-improved-prefix-depths-78-and-75). These gates keep their original dyadic *exponent* marks. The other test, the old 20-bit dyadic *endpoint* guard, can be shortened sharply at the same cutting prefixes:

| Residual | Final odd budget | Cutting prefix | Suffixes passing both late carry gates before reading endpoint | Minimum dyadic endpoint precision |
|---|---|---:|---:|---:|
| First | Exactly 54 | 78 | 4 | **2 bits** |
| Second | Exactly 54 | 75 | 13 | **6 bits** |
| First | Any h≥53 | 79 | 10 | **6 bits** |
| Second | Any h≥53 | 79 | 6 | **5 bits** |

Shortening the endpoint test does not strengthen the original cuts, nor does it apply to arbitrary prefixes. At one step earlier, the known 20-bit witnesses still pass and hence pass each shortened test as well. This is a width-83 result on two named branches, and it leaves the fixed (32,32) pair intact.

## Reproducible exact test

Use the two words and the constants in the pinned source above. In its final JS replay, build `Sq[t]` for each t=0,…,20 as follows (replace the single precision square array):
```js
const Sq=Array.from({length:21},(_,t)=>{
  const m=2**t, a=new Uint8Array(m);
  for(let j=0;j<m;j++) a[j*j%m]=1;
  return a;
});
```
Keep `M=2^20` for the inverses; an inverse mod M is also an inverse mod every smaller power of two. In the leaf of `scan` delete its old endpoint-guard line and replace `out.push([h,s])` by:
```js
let t=20;
while(t>=0) {
  const q=1n<<BigInt(t);
  if(Sq[t][Number(mod(x,q))] || Sq[t][Number(mod(x+del,q))]) break;
  --t;
}
out.push([h,s,t]);
```
The two prime checks are left untouched, so this records every relaxed continuation that survives both. The square guard at t is necessary for a genuine square and thus its failure is an exact rejection. Passing is monotone as precision falls. For the four rows above the largest passing t among the retained suffixes is respectively **1, 5, 5, 4**. These values certify both sufficiency and sharpness. To reproduce the table, replace the original replay's final loop with:
```js
for(const [i,z,h,n,t] of [[0,78,54,4,1],[1,75,54,13,5],
                           [0,79,null,10,5],[1,79,null,6,4]]) {
  const a=scan(R[i].t[4],z,h);
  if(a.length!==n || Math.max(...a.map(z=>z[2]))!==t) throw Error("bit cutoff");
  console.log(i,z,h,n,t+1);
}
```
For these tiny precisions the dyadic offset `del=27*2^17` vanishes, so the two candidate endpoint pieces reduce to one test. In the fixed-54 instructions, the first branch needs only to distinguish the squares 0,1 mod 4 from 2,3. The apparent 20-bit requirement belongs to a global filter, not to the already marked residues surviving those prime gates. This is an instance of the [same-address budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md): compress a read after intersecting on the same completions, not by choosing independent residue witnesses.
