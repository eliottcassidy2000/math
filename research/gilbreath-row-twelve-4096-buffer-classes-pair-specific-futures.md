# No two of the 4,096 row-twelve buffer classes can be merged on actual prime parity

**FINITE-EXACT.** A stationary observer whose state is a function of the current exact-lookahead buffer, and required to be correct from the beginning, cannot identify any two of the 4,096 row-twelve buffers on the actual odd-prime half-gap parity tape. The proof uses no observations after prime 55,986,079. This addresses compressions of the shift register, not arbitrary machines with history-dependent states.

This continues [the finite-state lookahead theorem](https://github.com/eliottcassidy2000/math/blob/86b16ab2c7f28e55a999d8d1aebd86eb358a8658/research/gilbreath-prime-parity-sharp-finite-state-lookahead.md) and [the uniform zero-future bank through width six](https://github.com/eliottcassidy2000/math/blob/c8ad2df8b316d8c84adc4b3fbb6e805ab040aafb/research/gilbreath-actual-prime-stencils-sharp-memory-through-width-six.md). The [atlas entry on split clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) is a useful comparison: the two histories must share future marks, but these marks can be picked separately for each pair rather than once globally.

## Pair-specific futures

The tape bit is the parity of (p_(i+1)−p_i)/2. Row w is the stencil (1+X)^w over F_2. At exact lookahead, immediately after an arrival, the previous w bits form a buffer B. On any specified common future word, the difference between the next outputs of two buffers is independent of the future, since the stencil is linear. Let ell(B,C) be the first step whose output differs; compute it with an all-zero continuation. It lies in [1,w] for distinct buffers: the latest differing bit has a final contribution with coefficient 1. Thus B and C cannot occupy the same machine state at two occurrences followed by the same ell-bit future word. The machine itself may be nonlinear.

Use the set of observed ell-bit futures of each past buffer. At width twelve, through 25,000,000, only seven of the 8,386,560 unordered pairs lack a common future of the required length in the certificate below. The obstruction graph at that cutoff therefore contains a clique of 4,091 buffer classes (discard buffers 0,2,6,13,32). For row widths 7 to 11 no pair is missing at the same cutoff. The seven residual pairs at row twelve close by 55,986,079:

| Buffers | Future length | Future word as integer | Endpoint of verifying replay window |
|---|---:|---:|---:|
| 0,17 | 12 | 1518 | 55986079 |
| 0,34 | 11 | 759 | 26688107 |
| 0,68 | 10 | 759 | 26688121 |
| 2,19 | 12 | 3485 | 28756729 |
| 6,23 | 12 | 4093 | 31329359 |
| 13,28 | 12 | 3019 | 34507189 |
| 32,49 | 12 | 1870 | 26407957 |

The scope matters: a general machine may occupy different internal states on different occurrences of the same buffer. Pair-specific futures establish the incompatibility of complete buffer fibers, not that one can choose a single occurrence per buffer that gives all pairwise contradictions. A common continuation for every buffer (as in the width-six result) does give the unrestricted lower bound.

## Unrestricted machines: one shared future

For an arbitrary stationary machine rather than a buffer quotient, hold one future word fixed for *all* witnesses. The earliest full shared bank found at each of widths 7, 8, 9 ends at primes 523333, 2664089, 19404443 respectively. The future words as integers are 123, 255, 485 (padded to width); every past buffer occurs before that same word. This gives exact unrestricted memory 128, 256, 512 for every stencil of those widths at exact lookahead, required to be correct on the tested prefix. My ten-bit fixed future 1015 gives 1,023 distinct past buffers through 100,000,000 (only buffer 81 missing). The concurrent [optimized suffix proof](https://github.com/eliottcassidy2000/math/blob/cbf57d0593505d2d1df3543ea715812606053194/research/weil-gilbreath-actual-prime-state-width-ten-optimized-common-suffix.md) gives the full 1,024 by prime 85,601,371 with another suffix; this supersedes the ten-bit diagnostic. For row twelve the best single future at the tested 55,986,079 endpoint gives 1,841 states, separate from the 4,096 bound for buffer quotients. None of these finite scans guarantees witnesses arbitrarily far along the tape.

Replay patch for the common future: use the same prime loop with the indicated larger cutoff if needed, keep the rolling 2w-bit window, and set B[acc >>> w] for windows with (acc & ((1 << w) − 1)) equal to the specified future word. The final count is the number of nonzero entries. A fixed common future distinguishes every pair in that bank because the shift response is injective.

## Exact replay of the buffer relation

The scan retains full 2w-bit windows as a convenient common endpoint convention. Storing only the needed ell prefix gives the same verified witnesses.

```js
const N=55986079,C=new Uint8Array(N+1),F=[];
for(let p=2;p*p<=N;p++)if(!C[p])for(let j=p*p;j<=N;j+=p) C[j]=1;
let prev=0;
for(let p=3;p<=N;p+=2)if(!C[p]){
  if(prev) F.push([((p-prev)/2)&1,p]);
  prev=p;
}
function cert(w, limit, missing=null){
 const m=1<<w, mask=m-1, win=(1<<(2*w))-1;
 const lens=Array.from({length:w},(_,j)=>Math.ceil(2**(j+1)/32));
 const S=lens.map(W=>new Uint32Array(m*W));
 let P=0;for(let i=0;i<w;i++)if((i&w)===i)P|=1<<(w-1-i);
 const parity=x=>{x^=x>>>16;x^=x>>>8;x^=x>>>4;return (0x6996>>(x&15))&1;};
 const L=Uint8Array.from({length:m},(_,a)=>{
   for(let t=0;t<w;t++) if(parity((a<<t)&P)) return t+1;
   return 0;
 });
 let acc=0,n=0;
 for(const [bit,p] of F){
   if(p>limit) break;
   acc=((acc<<1)|bit)&win;
   if(++n<2*w)continue;
   const a=acc>>>w;let v=acc&mask;
   for(let j=w-1;j>=0;j--,v>>=1)S[j][a*lens[j]+(v>>>5)]|=1<<(v&31);
 }
 const bad=[];
 function check(a,b){
   const j=L[a^b]-1,W=lens[j],s=S[j];
   for(let i=0;i<W;i++)if(s[a*W+i]&s[b*W+i])return;
   bad.push([a,b,j+1]);
 }
 if(missing)for(const [a,b] of missing) check(a,b);
 else for(let a=0;a<m;a++)for(let b=a+1;b<m;b++)check(a,b);
 return bad;
}
for(let w=7;w<=11;w++)if(cert(w,25000000).length)throw Error(w);
const bad=cert(12,25000000);
if(JSON.stringify(bad)!=='[[0,17,12],[0,34,11],[0,68,10],[2,19,12],[6,23,12],[13,28,12],[32,49,12]]'
   || cert(12,N,bad).length) throw Error(JSON.stringify(bad));
```
