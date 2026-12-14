# A speed-one Rule 30 characteristic has a support-level arrow of time

For the [fair-input Rule 30 flip process](https://github.com/eliottcassidy2000/math/commit/dc0e2b01904771095b857b2247d4b089df07f6f2), every finite word 1101 followed by n zeros occurs with positive probability, whereas its reverse, n zeros followed by 1011, is impossible for n≥4. Length eight is the first horizon where forward and reversed **supports** differ; their weights already differ at length four. In particular the directed relative entropy of the length-L laws against their reversals is infinite for every L≥8. This is not a fixed-seed or center-column conclusion.

**Positive cylinder.** In the moving right tail, U(x)_j=x_j XOR (x_(j+1) OR x_(j+2)). The periodic spatial row (010001)∞ has forward chain
```
(010001)∞ -> (110)∞ -> (001)∞ -> 1∞ -> 0∞ .
```
The OR of the first two coordinates reads 1101000… . For a desired prefix of length n+4, only 2(n+4) initial tail bits are needed, so the cylinder has fair mass at least 4^(-(n+4)).

**Forbidden reverse.** After n no-flips, the future tail is G^n(z) for arbitrary z, where G(z)=U(00 z). The initial eight bits of G^n(z) determine the next four flips. Enumerating the 256 possible first-eight-bit states gives no 1011 after applying G^4. Since G^(n−4)z is an admissible arbitrary input to G^4, that exclusion holds for all n≥4. No mixing assumption enters.

**Minimal length and count.** A full 16-bit enumeration gives the exact two exceptional eighth-length counts 33 versus zero, and from the same enumeration all 2^7 seventh-length words occur. At length four, the two weights P(0011)=9/256 and P(1100)=8/256 already distinguish time direction. If a word has positive probability but its reversal has zero, the finite relative entropy summand on that word is infinite. Appending any length and summing over extensions preserves the zero on the reversed marginal.

Replay, using low bit first:
```js
const mask=255;
const U=x=>x^((x>>>1)|(x>>>2));
const G=x=>((x<<2)^((x<<1)|x))&mask;
function trace(x,n){let w=0;for(let t=0;t<n;t++){w=2*w+Number((x&3)!==0);x=U(x)}return w}
for(let x=0;x<256;x++){let z=x;for(let j=0;j<4;j++)z=G(z);if(trace(z,4)===11)throw Error("reverse")}
const c=new Uint32Array(256);
for(let x=0;x<65536;x++)c[trace(x,8)]++;
if(c[208]!==33||c[11]!==0)throw Error("support gap");
for(let j=0;j<128;j++)if(c[2*j]+c[2*j+1]===0)throw Error("earlier gap");
const prefix=w=>c.slice(16*w,16*(w+1)).reduce((a,b)=>a+b,0)/256;
if(prefix(3)!==9||prefix(12)!==8)throw Error("weights");
```
This distinguishes admissible finite forecasts, not just their multiplicities or the number of hidden states in a probabilistic model.
