# An occurrence cograph sharpens prime-stencil memory

The [pair-specific future census](https://github.com/eliottcassidy2000/math/blob/aada3b88fd3dc79c2f11c696670594f6aec6c5bc/research/gilbreath-row-twelve-4096-buffer-classes-pair-specific-futures.md) distinguishes all width-twelve shift-register buffers, but a general machine need not use the same state at every occurrence of a buffer. The [single shared future](https://github.com/eliottcassidy2000/math/blob/cbf57d0593505d2d1df3543ea715812606053194/research/weil-gilbreath-actual-prime-state-width-ten-optimized-common-suffix.md) gives a lower bound for general machines, but one shared future is stronger than necessary. The best finite certificate using mutually conflicting **individual occurrences** has a simple exact recursion.

## Alternate disjoint union and complete join

Use an actual observed w-bit buffer B and next w-bit word F. Compute Z(B), the next w outputs with zero future, for the row-w stencil. It is injective since the coefficient at the oldest tap is one and the equations are triangular. The first time the outputs of two buffers differ under any shared input is the first differing bit of the two Z words.

Make two occurrences adjacent if their F words still agree through that first differing output bit. Adjacent occurrences cannot use the same state in any stationary deterministic machine correct on the observed tape, even if the internal state depends on unobserved history beyond B. This is a graph of occurrences, not a graph of buffer labels.

At a prefix with no difference yet, split first by the next input bit. Across different input bits there are no edges, since the necessary common input has failed. Within one input choice, split by the next Z bit. The two resulting groups are completely joined, because that bit differs before their shared input has ended. Recurse in each group. A leaf of any nonempty identical (B,F) class has clique number one. Thus the recursion for clique number is
```
K = max(K_00 + K_01, K_10 + K_11)
```
with the first subscript input, second subscript Z. The same recursion gives the chromatic number: a disjoint union takes the maximum, and a complete join takes the sum. This does not assert the coloring extends to a deterministic update rule. It does make the lower bound optimal among *pairwise occurrence conflicts* at the given cutoff. To recover the actual clique choose the maximizing input at each node and recurse through both output children. The chosen input can vary after the corresponding output branches have diverged, so no single future is necessary for the whole clique.

## Consequence for actual primes

For the odd-prime half-gap parity tape, the computation gives 2,048 mutually conflicting occurrences at width eleven by the cutoff 85,000,000. This reaches the general 2^w shift-register upper bound; it is not restricted to machines whose states are functions of the buffer. At width twelve it gives 3,110 occurrences by the cutoff 56,000,000, 4,050 by 200,000,000, and **all 4,096 by 300,000,000**. Thus widths eleven and twelve are both fully sharp for unrestricted stationary machines, not just shift-register quotients. The archived [2048-step AMM adjoint horizon](https://github.com/eliottcassidy2000/math/blob/663eb4b8a3546949272e0067e1dfaaf0aabce2ec/01-canon/theorems/THM-3601-amm-r2048-terminal-failure-adjoint-horizon.md) is a separate use of the same power of two: there a later contradiction forces a particular earlier departure, whereas here pairwise future contradictions force distinct states.

Neither construction settles integer Gilbreath heights, nor does the finite prime census imply the same lower bound for machines permitted to start arbitrarily late.

## Exact replay through 200 million

```js
const N=200000001, ws=[11,12], C=new Uint8Array((N>>1)+1);
for(let p=3;p*p<=N;p+=2)if(!C[p>>1])for(let j=p*p;j<=N;j+=2*p)C[j>>1]=1;
const parity=x=>{x^=x>>>16;x^=x>>>8;x^=x>>>4;return (0x6996>>(x&15))&1;};
function bank(w){
 const n=1<<w,mask=n-1,seen=new Uint16Array(n*n);
 const dil=Int32Array.from({length:n},(_,x)=>{let y=0;for(let k=0;k<w;k++)y|=((x>>k)&1)<<(2*k);return y;});
 let P=0;for(let i=0;i<w;i++)if((i&w)===i)P|=1<<(w-1-i);
 const past=Int32Array.from({length:n},(_,a)=>{let y=0;for(let t=0;t<w;t++) y=(y<<1)|parity((a<<t)&P);return dil[y];});
 if(new Set(past).size!==n)throw Error("not invertible");
 return {w,n,mask,seen,dil,past,acc:0};
}
const R=ws.map(bank),cutoffs=new Set([25000000,56000000,85000000,100000000,150000000,200000000]),results=[];
function evaluate(R,p){for(const {w,n,seen} of R){
 let a=seen.slice(),k=n*n;
 while(k>1){k/=4;for(let j=0;j<k;j++){let i=4*j;a[j]=Math.max(a[i]+a[i+1],a[i+2]+a[i+3]);}}
 results.push([p,w,a[0]]);
}}
let prev=0,len=0;for(let p=3;p<=N;p+=2){
 if(cutoffs.has(p-1))evaluate(R,p-1);
 if(C[p>>1])continue;
 if(prev){const bit=((p-prev)/2)&1;len++;
 for(const b of R){
 b.acc=((b.acc<<1)|bit)&((b.n*b.n)-1);
 if(len>=2*b.w)b.seen[b.past[b.acc>>>b.w]|(b.dil[b.acc&b.mask]<<1)]=1;
 }}
 prev=p;
}
evaluate(R,N);if(results.filter(([p,w,k])=>(p===85000000&&w===11&&k===2048)||(p===200000000&&w===12&&k===4050)||(p===56000000&&w===12&&k===3110)).length!==3)throw Error(JSON.stringify(results));console.log(results);
```

## Packed sieve extension to 300 million (width twelve)

The next block is standalone. It gives the successive width-twelve counts 4,050, 4,084, and 4,096 at cutoffs 200, 250, and 300 million.

```js
const exact=(()=>{
const N=300000001, ws=[12], C=new Uint8Array((N>>>4)+1);
for(let p=3;p*p<=N;p+=2)if(!(C[p>>>4]&(1<<((p>>>1)&7))))for(let j=p*p;j<=N;j+=2*p)C[j>>>4]|=1<<((j>>>1)&7);
const parity=x=>{x^=x>>>16;x^=x>>>8;x^=x>>>4;return (0x6996>>(x&15))&1;};
function bank(w){
 const n=1<<w,mask=n-1,seen=new Uint16Array(n*n);
 const dil=Int32Array.from({length:n},(_,x)=>{let y=0;for(let k=0;k<w;k++)y|=((x>>k)&1)<<(2*k);return y;});
 let P=0;for(let i=0;i<w;i++)if((i&w)===i)P|=1<<(w-1-i);
 const past=Int32Array.from({length:n},(_,a)=>{let y=0;for(let t=0;t<w;t++) y=(y<<1)|parity((a<<t)&P);return dil[y];});
 if(new Set(past).size!==n)throw Error("not invertible");
 return {w,n,mask,seen,dil,past,acc:0};
}
const R=ws.map(bank),cutoffs=new Set([200000000,250000000,300000000,350000000,400000000,450000000]),results=[];
function evaluate(R,p){for(const {w,n,seen} of R){
 let a=seen.slice(),k=n*n;
 while(k>1){k/=4;for(let j=0;j<k;j++){let i=4*j;a[j]=Math.max(a[i]+a[i+1],a[i+2]+a[i+3]);}}
 results.push([p,w,a[0]]);
}}
let prev=0,len=0;for(let p=3;p<=N;p+=2){
 if(cutoffs.has(p-1)){evaluate(R,p-1);if(results.at(-1)[2]===4096)return results;}
 if(C[p>>>4]&(1<<((p>>>1)&7)))continue;
 if(prev){const bit=((p-prev)/2)&1;len++;
 for(const b of R){
 b.acc=((b.acc<<1)|bit)&((b.n*b.n)-1);
 if(len>=2*b.w)b.seen[b.past[b.acc>>>b.w]|(b.dil[b.acc&b.mask]<<1)]=1;
 }}
 prev=p;
}
evaluate(R,N);return results;
})();
if(JSON.stringify(exact)!=="[[200000000,12,4050],[250000000,12,4084],[300000000,12,4096]]")throw Error(JSON.stringify(exact));
```
