# A single dyadic prime-ending chord on the million-gap panel

**FINITE-EXACT** on the first 2^20 half-gaps from 3, ending at 16,290,089. **PROVED** for the algebraic identity; **OPEN** for a growing cap/reset or a uniform anchored-wall certificate.

This extends the [coarse collar](https://github.com/eliottcassidy2000/math/blob/bd026b61d6a485373be562ff4578b88e357f26df/research/gilbreath-million-gap-coarse-parity-renewal-368-and-219-driver-certificates.md) and [Riemann's chord coefficients](https://github.com/eliottcassidy2000/math/blob/6c8b82dfb22ece8232a8c462722401af35cd7ee1/research/riemann-gilbreath-dyadic-prime-ending-chord-tensor.md). The [tensor atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/840930f34acbc3409603fb1ce906eb48e7a30f20/abstract-concepts/gilbreath-mixed-carry-matching-rank-and-actual-four-by-four-prime-grid.md) distinguishes a known basis from an unmarked rank; the issue here is exact support in the marked basis, not rank or ordinary word distance.

With p_0=3, endpoint j means incoming half-gap (p_(j+1)-p_j)/2. Put c_i=((p_(j-i)-p_(j-i-h))/2) mod 2 for i=0,...,h. For h a power of two, the band of driver bits e_h,...,e_(2h-1) is exactly Newton coefficients 1,...,h of c. Shift the band one row left: e_(h-1),...,e_(2h-2) are coefficients 0,...,h-1, by adjacent subtraction modulo 2 and Lucas. This shifted band compares two disjoint h-site words of prime endings, with no shared endpoint. The difference in the two weights is exactly the ordinary integer difference between the two bits c_0 and (c_0 XOR c_h); in particular it has magnitude at most one. A zero ordinary band means the two overlapping words are identical or complementary; a zero shifted band means the two disjoint words are identical, not complementary.

| h | Ordinary minimum (count) | First j | Shifted minimum (count) | First j |
|---:|---:|---:|---:|---:|
| 4 | 0 (69473) | 31 | 0 (66087) | 8 |
| 8 | 0 (4897) | 426 | 0 (4502) | 1072 |
| 16 | 0 (21) | 44266 | 0 (31) | 24215 |
| 32 | 2 (1) | 799256 | 2 (2) | 799255 |
| 64 | 14 (5) | 117569 | 14 (3) | 117569 |
| 128 | 35 (1) | 481263 | 36 (1) | 481263 |
| 256 | 91 (2) | 477301 | 91 (2) | 301713 |

For h=256 either pass supplies at least **91** ones at every j=512,...,1,048,575 without accessing earlier driver reports. The shifted band uses exactly 256 named driver reports, rows 255–510. With the independently supplied row-146 binary reset and cap 77, any 76 correctly certified ones cool the incoming value to <=1. Thus the 256 driver reports tolerate 15 arbitrary wrong driver bits or erasures in total under the corresponding lower-bound test, and require no information from drivers 146–254. This does not improve the earlier 368-bit *raw history prefix* bound. Nor is it a 15-error guarantee for raw prime endings or half-gaps.

At h=16, of 21 ordinary zero bands, 15 are literal repeats and 6 complements. At the first complement (j=44266, p_j=535991), the shifted band has weight one. At h=256, endpoints 477301 and 7425 have the same common mismatch count 128 on the disjoint 256-site words, but their ordinary driver counts are 91 and 149 (shifted 92 and 149). So a count of differing endings, even on an actual prime tape, does not determine cooling capacity. The first tight shifted endpoint is j=301713 (p_j=4282631); its ordinary count is 92.

The length is essential: [the fixed-window Shiu obstruction](https://github.com/eliottcassidy2000/math/blob/7d5b09618c11608c4c325650ab9bf49143a04c48/research/erdos-gilbreath-shiu-zero-driver-collars-exact-prime-ending-kernel.md) prevents any uniform positive fixed-band bound. A valid unbounded use would need an endpoint-dependent band, or a compatible arithmetic guarantee that the incoming height is already small at endpoints with too few ones.

## Exact replay

Pack endpoints into 32-bit words. Driver row update is e_(r+1)(j)=e_r(j) XOR e_r(j-1), with wrap between words but not into the prefix. Bit planes count ones independently at each endpoint. The following returns the table; direct Newton evaluation also checks the three named endpoints at h=256 and the first h=16 complement.

```js
console.log((()=> {
const M=16290089,N=1048576,c=new Uint8Array(M+1),p=[];
for(let k=3;k*k<=M;k+=2)if(!c[k])for(let t=k*k;t<=M;t+=2*k)c[t]=1;
for(let k=3;k<=M;k+=2)if(!c[k])p.push(k);
if(p.length!==N+1)throw Error(p.length);
const W=N>>>5, a=new Uint32Array(W), out={};
for(let j=1;j<N;j++)if(((p[j]-p[j-1])/2)&1)a[j>>>5]|=1<<(j&31);
let r=0; const advance=()=>{for(let w=W-1;w>=0;w--)a[w]^=(a[w]<<1)|(w?a[w-1]>>>31:0);r++;};
for(let h=4;h<=256;h*=2){
 while(r<h-1)advance();
 const prev=a.slice(), bit=Array.from({length:1+Math.log2(h)},()=>new Uint32Array(W));
 while(r<2*h-1){
  advance();
  for(let w=0;w<W;w++){
   let x=a[w];
   for(let k=0;x;k++){const z=bit[k][w];bit[k][w]=z^x;x&=z;}
  }
 }
 const S=()=>({min:h,count:0,first:-1,same:0,opposite:0});
 const raw=S(),shift=S();
 function put(v,j,w){if(w<v.min){v.min=w;v.count=0;v.first=j;}if(w===v.min)v.count++;
 if(!w){if(((p[j]-p[j-h])/2)&1)v.opposite++;else v.same++;}}
 for(let j=2*h;j<N;j++){
  const w=j>>>5,k=j&31; let v=0;
  for(let t=0;t<bit.length;t++)v|=((bit[t][w]>>>k)&1)<<t;
  put(raw,j,v);put(shift,j,v+((prev[w]>>>k)&1)-((a[w]>>>k)&1));
 }
 for(let v of [raw,shift]){const j=v.first;v.prime=p[j];let u=[];
 for(let i=0;i<=h;i++)u.push(((p[j-i]-p[j-i-h])/2)&1);
 v.changes=u.slice(1).reduce((z,b,i)=>z+(b!==u[i]),0);v.mismatches=u.slice(0,h).reduce((z,b)=>z+b,0);
 }
 out[h]={raw,shift};
}
return out;
})());
```
