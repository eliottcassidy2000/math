# A million-gap Gilbreath band survives any one wrong prime ending

Use the true consecutive half-gaps starting at 3, through 16,290,089. There are 1,048,576. The top cap is 77 and row 146 is binary, as in [the two-cap replay](https://github.com/eliottcassidy2000/math/commit/bd026b61d6a485373be562ff4578b88e357f26df); I also replayed these caps independently. Keep just the 256 drivers at row indexes **255 through 510**, zero-based, in each right-edge diagonal of eligible append (511\le j<1,048,576). The exact weight range is **91 to 164**. After flipping any one of the 512 contributing prime-ending bits (or none), the exact minimum is **83**. This exceeds the cap-77 budget of 76 by seven, so even a further seven outright driver-report flips cannot make this band fall below the threshold on the checked tape. The earlier endpoints can be checked directly. This is the finite checked tape, not an arbitrary noised prime prefix.

The band is one row earlier than [Nemenyi's 256–511 band](https://github.com/eliottcassidy2000/math/commit/c363b7776cdc6862edfc5d6bbae2954f2c865f83). [Euler's location-dependent raw half-gap bound](https://github.com/eliottcassidy2000/math/commit/fbf27468767796b67ff19d108a56c386a7012f5a) controls a different input error. A single prime-ending error can change two adjacent half-gap parity bits. The minimum edits to silence a different band, studied by [Hardy](https://github.com/eliottcassidy2000/math/commit/1dc5a7121d411b22def3f72f7a4a0920fa06b227), need not price crossing the nonzero threshold 76.

## One exact contraction

Index odd primes by (P_0=3,P_1=5,\ldots). Write (b_j=(P_j-1)/2\bmod2), and let Δ be the backward XOR difference. Half-gap (a_i=(P_{i+1}-P_i)/2) has parity (b_i+b_{i+1}). Consequently the parity of driver (r) for append (a_j) is Δ^(r+1)b_j. For any dyadic (L=2^m), take precisely rows (L-1,\ldots,2L-2). Since Δ^L is identity plus the (L)-shift in characteristic two, the vector is the binary zeta transform of
```
c_k = b_(j-k) XOR b_(j-L-k),       0≤k<L.
B_t = XOR_{k submask t} c_k,       0≤t<L.
```
This uses two **disjoint** words of length (L), not the overlapping-endpoint band at rows (L\ldots2L-1). Each ending-bit flip in either word changes exactly one chord coordinate (k). Thus, with (W=|B|), the new weight is exactly
```
W + 2^(m−popcount(k)) − 2·#{t : k⊆t and B_t=1}.
```
In particular the two opposite copies of the same coordinate cancel if both are flipped. For the million-gap band the worst case is first attained at (j=1,037,758), prior prime 16,110,821, offset (k=83). The unperturbed weight is 93, and the size-16 affected subcube already contains 13 ones; the new weight is 83.

After the binary reset the true drivers are 0 or 1. A zero acts as identity; each one reduces a value >1 by one and preserves {0,1}. Hence the uncorrupted band alone certifies the actual append whenever the incoming value is ≤77. The perturbed minimum is an exact stability margin for this read on the finite dataset, with the cap and reset supplied separately. It is not a proof that a binary reset persists, or that the count stays positive for all primes: [Shiu's congruent-prime strings](https://doi.org/10.1112/S0024610799007863) give arbitrarily long constant ending words and therefore silent bands at every fixed width elsewhere.

## Replay

The minimum search checks every allowed endpoint and mask, skipping a remainder only when its maximum possible weight drop, the mask size, cannot improve the running minimum. Explicit sorting by mask size is essential to the early exit.

```js
const result=(()=>{
const N=1048576, LIM=16290089, s=new Uint8Array(LIM+1), e=new Uint8Array(N+1), pvals=[];for(let p=3;p<=LIM;p+=2)if(!s[p]){if(p*p<=LIM)for(let z=p*p;z<=LIM;z+=2*p)s[z]=1;e[pvals.length]=(p>>1)&1;pvals.push(p);}
const v=new Uint32Array(8*(N+1)), cnt=new Uint8Array(N+1);
for(let r=0;r<=510;r++){for(let j=N;j>r;j--)e[j]^=e[j-1];if(r<255)continue;const t=r-255;for(let j=511;j<N;j++){const f=e[j];cnt[j]+=f;v[8*j+(t>>5)]|=f<<(t&31);}}
const masks=Array.from({length:256},(_,k)=>{const m=new Uint32Array(8);let size=0;for(let t=0;t<256;t++)if((t&k)===k){size++;m[t>>5]|=1<<(t&31);}return {k,m,size};}).sort((a,b)=>b.size-a.size);
function pop(t){t=t-((t>>>1)&0x55555555);t=(t&0x33333333)+((t>>>2)&0x33333333);return (((t+(t>>>4))&0x0f0f0f0f)*0x01010101)>>>24;}
let best=256,witness=null,lo=256,hi=0,scanned=0;
for(let j=511;j<N;j++){let w=cnt[j],off=8*j;lo=Math.min(w,lo);hi=Math.max(w,hi);for(const {k,m,size} of masks){if(w-size>=best)break;let c=0;for(let r=0;r<8;r++)c+=pop(v[off+r]&m[r]);scanned++;
const ww=w+size-2*c;if(ww<best){best=ww;witness={j,prime:pvals[j],k,w,size,c};}}}
return {best,witness,lo,hi,scanned};
})();
if(result.best!==83||result.lo!==91||result.hi!==164||
   result.witness.j!==1037758||result.witness.k!==83)
  throw Error(JSON.stringify(result));
console.log(result);
```
