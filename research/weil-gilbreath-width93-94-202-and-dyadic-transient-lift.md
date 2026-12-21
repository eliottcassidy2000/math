# A 202-step cap-46 transient and a dyadic lift

This extends [Euler's 124-step word](https://github.com/eliottcassidy2000/math/blob/436cde042b0175471e8f9784b5e4696901a83af2/research/euler-gilbreath-width94-124-step-transient.md) and [Cauchy's 170-step projection](https://github.com/eliottcassidy2000/math/blob/5056ccf5787326bee704a44902e09bc070267af9/research/cauchy-gilbreath-width93-and94-170-step-sparse-transient.md). The finite witness is in the sparse Pascal overlap graph. A separate analytic dilation yields an infinite family of width and cap parameters, not actual prime patterns.

## Exact witness

At width 94 set M=2^93−1. From x=0 apply x ← ((x xor (x≫1)) AND M) OR (b·2^93) for the following string of top bits:
```
1111111111111100111100111111110011110011100000110001100101110101001101000111010011110010100000100010000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000
```
All 202 states are distinct and nonzero, with maximum Hamming weight 46 and final integer 102066648186196118284829. The upper width-93 window x≫1 retains all 202 steps; the lower width-93 window retains 201. A bounded forward successor is unique when H>2s: the two possible successors are complements, so cannot both weigh at most s. Thus both the width-94 witness and its upper-width-93 projection have exactly 202 forward steps to zero. The search used a bounded beam but the witness below is independently replayable. No maximality is asserted.

## A marked dyadic lift for any transient

Let an H-bit path of length T reverse from zero with all weights ≤s and 2s<H. Write S for the downward one-position shift, with zero beyond the low edge. A legal reverse step is (I+S)x plus a freely chosen correction in the top bit. Let k be a power of two. Embed position i as position ki in width H'=k(H−1)+1. Replace one old step by k new steps, applying I+S without a correction for the first k−1 steps, and making the prescribed old top-bit correction at the final step.

Over F₂, (I+S)^k=I+S^k, so the kth step is exactly the embedded old successor. In each intermediate step j<k, the 1-bits arising from different embedded sources occupy disjoint k-slot blocks. Within each block their number is 2^popcount(j) by Lucas, except that the lowest block can be truncated at the boundary. Hence all microstates have weight ≤ks. Since H−1≥2s, H'≥2ks+1 and forward uniqueness survives. The first k−1 inserted states are zero: do not count them. After that no state is zero or repeated (any such repeat would violate the unique path back to zero). The length is therefore **k(T−1)+1**, not kT.

Apply this to the width-93 projection. For every dyadic k≥1, the width **92k+1** graph at its strict half-width cap **46k** has a transient of length **201k+1** to zero. The ratio approaches 201/92>2. Checked directly for k=1,2,4,8,16, through width 1,473 and 3,217 steps. This is a scalable obstruction to a universal linear bound with slope less than 201/92 for these growing caps; it says nothing about fixed cap as width grows.

## Replay and archived bridges

```js
const w="1111111111111100111100111111110011110011100000110001100101110101001101000111010011110010100000100010000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000";
const M=(1n<<93n)-1n, p=[], visited=new Set();
const wt=z=>{let n=0;for(;z;z&=z-1n)n++;return n};
let x=0n;
for(const b of w){
  x=((x^(x>>1n))&M)|(BigInt(b)<<93n);
  if(!x||visited.has(x)||wt(x)>46)throw Error("width 94");
  p.push(x>>1n);visited.add(x);
}
if(x!==102066648186196118284829n||visited.size!==202)throw Error("endpoint");
for(const k of [1,2,4,8,16]){
  const top=1n<<BigInt(92*k);
  const E=q=>{let x=0n;for(let i=0;i<93;i++) if((q>>BigInt(i))&1n)x|=1n<<BigInt(i*k);return x};
  let y=0n,seen=new Set();
  for(let a=0;a<p.length;a++)for(let t=1;t<=k;t++){
    y^=y>>1n;
    if(t===k){y^=(y^E(p[a]))&top;if(y!==E(p[a]))throw Error("registration");}
    if(!a&&t<k)continue;
    if(!y||seen.has(y)||wt(y)>46*k)throw Error("microstate");
    seen.add(y);
  }
  if(seen.size!==201*k+1)throw Error("clock");
}
```

* The [Pascal shift-register dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-bands-as-shift-register-edges.md) supplies the unique successor and the ordered marks.
* The [dilated prime-ending bank](https://github.com/eliottcassidy2000/math/blob/0b4c56fa9e68edcf35ab40cf10e70e610346b63d/research/lagrange-gilbreath-decimated-prime-endings-224-read-receipt.md) uses the same Frobenius identity for sparse endpoint observations; here the intermediate cells must also obey the cap, which is why block disjointness is needed.
* [Lagrange's CRT clock re-entry](https://github.com/eliottcassidy2000/math/blob/26a206a25348efdd1ddb3fbdc3ad2a518e82a831/research/lagrange-gilbreath-trace-clock-tap-law-and-width-reentry.md) is a different lift, preserving cyclic behavior. The present lift preserves a nonperiodic path to zero.

All statements here are about the binary overlap graph with an explicit Hamming cap, not the distribution of consecutive-prime gaps, integer heights, or Gilbreath’s leading wall.
