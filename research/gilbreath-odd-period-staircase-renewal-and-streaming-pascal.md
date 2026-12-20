# Odd-period components replenish staircase bands, and exact band counts stream

The [arbitrary-append staircase certificate](https://github.com/eliottcassidy2000/math/blob/100084fa7761d8470f0c0590d9419034895c5c9e/research/gilbreath-robust-multiple-append-staircase-certificate.md) gives a strong finite variant of Gilbreath. [Euler's adaptive integer-debt bound](https://github.com/eliottcassidy2000/math/blob/9d418d4669b98497fde7b9db71926b5948d41600/research/euler-gilbreath-adaptive-staircase-integer-debt.md) sharpens the band prices. Here is a sufficient structural renewal criterion, plus a faster implementation for genuine prime prefixes.

## An odd period component cannot be hidden by any append history

Suppose the original binary tail agrees, on a contiguous segment starting at its first binary site, with a periodic word of fundamental period m=dM, where d is a power of two and M>1 is odd. (The whole remaining original edge is binary, even if just this segment is periodic.) Take B=max of the original integer cap and the allowed future half-gap cap. At stage t>=0 put W_t equal to the least power of two at least t+d. Every block of M W_t sites in that segment contains **at least W_t/d ones and W_t/d zeros** in the stage-t parity row, whatever half-gaps were appended. In particular a band of length
```
       M W_t ceil(B d / W_t)
```
is enough for the robust staircase. Whenever the sum of these K band lengths fits inside the periodic segment, all K bounded appends pass, with no interior holes before each of them. Since m is fixed, the required segment length is O(m B K + M K^2 + m K). An idealized infinite binary tail of this sort supplies a band at every finite stage; the statement about ordinary finite diagonals uses only finite segments.

Proof: Work over F2 with forward shift S and difference Delta=S+1. For parity rows b^(t), the right-edge update gives Delta b^(t+1)=b^(t) on the common input positions, so Delta^t b^(t)=a on the indicated segment wherever the expression is defined. On cyclic m-periodic sequences use the coprime factors (S-1)^d and R(S)^d, where R=(S^M-1)/(S-1) and R(1)=1. The sequence a on one period splits into a_0+a_* with Delta^d a_0=0 and Delta invertible on the subspace of a_*. Here a_* is nonzero, otherwise S^d a=a and the period would be dyadic. Put v_t=Delta^(-t) a_* in that cyclic subspace. The remaining parity b^(t)-v_t on the original segment satisfies Delta^(t+d)=0 wherever defined: applying Delta^t leaves the nilpotent component. The integer-binomial recurrence (or raising Delta to the next power of two) shows it is W_t-periodic on this finite segment. Thus the append history can only add a dyadic-periodic mask.

The cyclic v_t is not constant on all classes modulo d, since that would place it in both coprime subspaces. Pick one class where it is nonconstant. A block of MW_t consecutive sites contains M representatives of each residue mod W_t, and each of the W_t/d residues refining that chosen class samples its whole M-cycle. The added mask is constant on this sample, so at least one 0 and one 1 survive in each. This proves the count and pays the integer band cost. The structural hypothesis is about the *right-edge parity on a segment*, not simply occasional prime gaps of a prescribed parity; no such renewal for actual primes is asserted.

## Stream the exact Pascal cost in logarithmic work per site

The proof of the original exact phase bank combines opposite halves of the residue-cost array in a binary recursion. Store its two-coordinate costs at every level. An arriving mark changes a single leaf cost, and affects just one fused coordinate at each level; update that path to the root in O(log(t+2)) work. Store O(t+1) numbers. This replaces rerunning the O(t+1) recursion after every trial endpoint. The same acceleration applies to Euler's adaptive band stopping rule. Applying P to produce the next parity row is a separate linear scan, not included in this per-site cost.

The streamed cost agreed with 45,000 direct recursive comparisons. With the packed prime-prefix diagonal construction of [the genuine fold ledger](https://github.com/eliottcassidy2000/math/commit/61de2b6fff7dd5b64eeb3865ae8df40786c06e96) and the adaptive integer debt, the actual prefix ending at **499,979** protects **255, 222, 171, 111** arbitrary appends at half-gap caps 16,32,64,128 respectively. This adaptive version certifies the leading 1, not the stronger no-hole property. The periodic theorem above uses the original full B reserve and does imply no holes on its intermediate edges.

Archive links: [Shiu's dyadic annulus](https://github.com/eliottcassidy2000/math/commit/7423efa7834a4d16c5e5e8abf2d62e252cb0a165) finds support not explained by dyadic periodicity, [BSD phase overlap blocks](https://github.com/eliottcassidy2000/math/blob/13dd8d297f12b5e9d2a7ffb2d8307aa487250f8a/research/gauss-bsd-phase-overlap-character-blocks.md) separate the prime-to-characteristic rotation from the local nilpotent part, and [the four-interval Gilbreath compiler](https://github.com/eliottcassidy2000/math/blob/1b386e70dd7eafa26f342569f8fb2956333d0ff0/research/gilbreath-five-unit-all-wheel-constant-interval-compiler.md) similarly compresses a long marked tape without identifying different histories.

## Streaming parity component

Replace calls to the direct polar recursion with one fresh bank per contemplated band. Feed (absolute index, stage parity bit) and read the exact worst-phase number of ones so far:
```js
function bank(t){
 let w=1;while(w<t)w*=2;
 const levels=[];for(let n=w,k=t;;n/=2){
  levels.push([new Int32Array(n),new Int32Array(n),k]);
  if(n===1)break;if(k>n/2)k-=n/2;
 }
 return (i,bit)=>{
  i&=w-1;levels[0][1-bit][i]++;
  for(let z=0;z<levels.length-1;z++){
   const [a,b,k]=levels[z],[c,d]=levels[z+1],h=a.length/2;i%=h;
   if(k<=h){c[i]=a[i]+a[i+h];d[i]=b[i]+b[i+h];}
   else{c[i]=Math.min(a[i]+a[i+h],b[i]+b[i+h]);d[i]=Math.min(a[i]+b[i+h],b[i]+a[i+h]);}
  }
  const [a,b,k]=levels.at(-1);return k?Math.min(a[0],b[0]):a[0];
 };
}

```
