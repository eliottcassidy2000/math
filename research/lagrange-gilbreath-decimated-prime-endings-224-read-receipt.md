# Decimated prime endings give a 224-read Gilbreath collar

**PROVED** identity; **FINITE-EXACT** read count with the supplied cap and reset. This combines [Shannon's decimated raw gap bank](https://github.com/eliottcassidy2000/math/blob/31d51e7bf382431de2a92999dd3eb9a213143cd3/research/shannon-gilbreath-meet-closed-decimated-driver-banks.md), the [shifted prime-ending band](https://github.com/eliottcassidy2000/math/blob/3a1e3c814675dd348144d007bb6da397d1124c82/research/lagrange-gilbreath-one-dyadic-chord-million-gap-spectrum.md), and the [arithmetic tensor atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/840930f34acbc3409603fb1ce906eb48e7a30f20/abstract-concepts/gilbreath-mixed-carry-matching-rank-and-actual-four-by-four-prime-grid.md). A parity of several driver cells is not the same measurement as one individual driver.

Write b(j)=(p_j−1)/2 modulo 2 for odd primes indexed from p_0=3. The driver at depth r at endpoint j has parity Δ^(r+1)b(j), with Δ the backward difference b(j)+b(j−1) over F₂. Lucas gives (1+X)^L=1+X^L for dyadic L, so defining Δ_L b(j)=b(j)+b(j−L) yields
```
e_(aL−1)(j) = Δ_L^a b(j),       a ≥ 1.
```
Thus the reads at j,j−L,...,j−(K−1)L give K−1 *individual* named driver bits (and the input label at a=0). No driver signs, exact gaps or other lanes are needed for this step. In contrast the whole-group gap bank yields Δ_L^a b(j−L+1)+Δ_L^a b(j−L), a comparison across neighboring phase lanes. The latter can be zero while the individual bit is one, or vice versa. One consumes a physical prime-ending read per address, the other a half-gap parity read; the first does not require querying two raw prime endings to form that parity.

On the 1,048,576-half-gap panel ending at 16,290,089, assume the previously supplied cap 77 and binary reset at depth 146. Use stride **32** and read the **224** prime endings at indexes j−32a, 0≤a≤223. At every endpoint j≥7136 (and j<1,048,576), the exact minimum over the panel is **76** odd drivers in depths 159,191,...,7135 (high indices 5 through 223). The first tight endpoint is j=482154, p_j=7,086,437, independently evaluated by successive XOR differences directly on its 224 sampled prime endings. Every successful endpoint is certified since binary drivers can only reduce an incoming height >1, and each one reduces it by precisely 1. The existing shorter-band verification covers the early endpoints. This is a sufficient fixed budget, not claimed optimal across strides, and it is not robust to arbitrary raw errors at the tight witness.

Selected comparable fixed-bank checkpoints (within each row, start means entire raw bank available):
| stride | source | reads | first eligible j | least paying count |
|---:|---|---:|---:|---:|
| 16 | endings | 232 | 3696 | 74 |
| 16 | half-gaps | 232 | 3712 | 75 |
| 32 | endings | 224 | 7136 | 76 |
| 32 | half-gaps | 224 | 7168 | 74 |
| 64 | endings | 224 | 14272 | 75 |
| 64 | half-gaps | 224 | 14336 | 75 |

Trading 261 raw half-gap parity reads for 224 actual prime-ending labels gives a longer lookback than the stride-four gap experiment. The distinct stride-32 banks have the same scale, yet one fails and the other succeeds at 224, so the measurement type matters. This leaves no slack for a fixed general argument: genuine silent fixed collars remain possible by [the Shiu obstruction](https://github.com/eliottcassidy2000/math/blob/7d5b09618c11608c4c325650ab9bf49143a04c48/research/erdos-gilbreath-shiu-zero-driver-collars-exact-prime-ending-kernel.md), and the incoming magnitude and actual reset must be obtained independently or by a joint endpoint-dependent certificate.

## Exact JavaScript replay
```js
console.log((()=> {
const M=16290089,N=1048576,W=N>>>5,c=new Uint8Array(M+1),p=[];
for(let q=3;q*q<=M;q+=2)if(!c[q])for(let t=q*q;t<=M;t+=2*q)c[t]=1;
for(let q=3;q<=M;q+=2)if(!c[q])p.push(q);if(p.length!==N+1)throw Error(p.length);
function run(L,type){
 const A=new Uint32Array(W),D=Array.from({length:9},()=>new Uint32Array(W));
 let start=type==="gap" ? L : 0;
 for(let j=start;j<N;j++){let z=type==="gap"?(p[j-L+1]-p[j-L])/2:(p[j]-1)/2;if(z&1)A[j>>>5]|=1<<(j&31);}
 const first= type==="gap" ? Math.ceil(146/L):Math.ceil(147/L), out=[];
 const step=()=>{const d=L>>>5,s=L&31;for(let w=W-1;w>=0;w--){const i=w-d;if(i<0)break;A[w]^=s?((A[i]<<s)|(i?A[i-1]>>>(32-s):0)):A[i];}};
 for(let r=0;r<245;r++){
  const jmin=type==="gap"?(r+1)*L:r*L;
  if(r>=first)for(let w=jmin>>>5;w<W;w++){let x=A[w];if(w===(jmin>>>5))x&=-1<<(jmin&31);
   for(let t=0;x;t++){const z=D[t][w];D[t][w]=z^x;x&=z;}}
  if([200,208,216,224,232,240,245].includes(r+1)){
   let min=256, j0=0, fails=0,last=-1;
   for(let j=jmin;j<N;j++){const w=j>>>5,k=j&31;let n=0;for(let t=0;t<8;t++)n|=((D[t][w]>>>k)&1)<<t;
    if(n<min){min=n;j0=j;}if(n<76){fails++;last=j;}
   }
   out.push({reads:r+1,start:jmin,min,j0,fails,last});
  }
  step();
 }
 return {L,type,out};
}
return [16,32,64].flatMap(L=>["gap","ending"].map(k=>run(L,k)));
})());
```
