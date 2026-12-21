# No three-probe affine contrast in the full K5 sparse palette

On the [23,851-mask strong-border K5 bank](https://github.com/eliottcassidy2000/math/blob/87503a92ec0a71f60c1ce8ba8362d60b02916ebb/research/shannon-chan-pak-k5-ten-adaptive-strong-border-query-budget.md), [Lagrange's nonlinear response signature](https://github.com/eliottcassidy2000/math/blob/d01fa32d330ddc4ff4c916581ad74cea8a742aa9/research/lagrange-chan-pak-k5-quartic-endpoint-register.md) excludes affine two-probe contrasts. The complete triple test is also negative: **no three distinct nonconstant response classes XOR to an affine function**, even one involving several arcs. In particular an individual arc cannot be recovered by XOR of at most three physical reports, with or without a known constant flip. Constant columns and repeated/complementary classes can only reduce a contrast to the already excluded cases.

There is nevertheless a literal **16-probe XOR identity** for an individual arc (up to one known flip). Take every submask U of 794880 and probe cross mask 16912 OR U. The XOR is 1 plus the orientation bit of core arc 0–1. The 16 masks lie within the supported alternating path whose complete cross mask is 811792, so they are legal strong-border probes after the same wrapper. Relabelling the core gives a 16-probe identity for any of its ten arcs. This bounds the shortest single-arc XOR between 4 and 16; it is not an exact minimum or a bound on arbitrary nonlinear decoding.

The nonlinear projection has rank 100 over F2. The whole response span modulo constants has rank 110, with all ten linear coordinate directions in the kernel of the nonlinear projection. So affine directions exist in the span even though no triple reaches one.

## Counting triples exactly

A triple can cancel all nonlinear terms only when the XOR of the first two nonlinear signatures equals the third. Compress signatures by a fixed linear 32-bit map to index candidates. Every exact match passes this filter; equality is then checked on the full signatures. There are 505 candidate triples after the filter and zero exact matches. Neither an injective hash assumption nor a probability bound is used. The lookup examines the complete unordered triple set through its first two indices.

Run the first block after copying the single `compile` function from Lagrange's cited replay. It constructs the same distinct response representatives; this block supplies the separate nonlinear check and span ranks.

```js
const C=compile(5).B;
const M=Array.from({length:10},(_,i)=>{let q=0n;for(let j=0;j<1024;j++)if(!(j>>i&1))q|=1n<<BigInt(j);return q;});
let lin=1n;for(let i=0;i<10;i++)lin|=1n<<BigInt(1<<i);
const A=C.map(z=>{let a=z.y;for(let i=0;i<10;i++)a^=(a&M[i])<<BigInt(1<<i);return {mask:z.mask,aff:(a&lin).toString(),nl:(a&~lin).toString()};});
const test=A=>{
 const n=A.length,N=A.map(x=>BigInt(x.nl)),L=A.map(x=>BigInt(x.aff));let seed=137,rng=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed;},G=Array.from({length:1024},rng);
 const H=Int32Array.from(N,x=>{let v=0,j=0;while(x){let a=Number(x&0xffffffffn)|0;for(;a;a&=a-1){const i=31-Math.clz32(a&-a);v^=G[j+i];}j+=32;x>>=32n;}return v;});
 const M=1<<16,K=new Int32Array(M),V=new Int32Array(M),Next=new Int32Array(n);V.fill(-1);Next.fill(-1);
 const h=x=>Math.imul(x^(x>>>16),0x45d9f3b)&(M-1);
 for(let i=0;i<n;i++){const x=H[i];let j=h(x);while(V[j]>=0&&K[j]!==x)j=(j+1)&(M-1);K[j]=x;Next[i]=V[j];V[j]=i;}
 let triples=0,fp=0,constants=0,single=0;const types={},examples={};
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){const x=H[a]^H[b];let j=h(x);while(V[j]>=0&&K[j]!==x)j=(j+1)&(M-1);if(V[j]<0)continue;
 for(let c=V[j];c>b;c=Next[c]){fp++;if((N[a]^N[b])!==N[c])continue;triples++;const t=(L[a]^L[b]^L[c])&~1n;
 let w=0;for(let m=t;m;m&=m-1n)w++;types[w]=(types[w]??0)+1;if(!w)constants++;if(w===1)single++;examples[t.toString()]??=[A[a].mask,A[b].mask,A[c].mask];
 }}
 return {triples,fp,constants,single,types,numOutputs:Object.keys(examples).length,examples};};
const z=test(A);
if(A.length!==23576||z.fp!==505||z.triples)throw Error("triple census");
function rank(A){const B=new Map();for(let a of A)while(a){let p=a&-a,b=B.get(p);if(!b){B.set(p,a);break;}a^=b;}return B.size;}
if(rank(A.map(x=>BigInt(x.nl)))!==100||
 rank(A.map(x=>(BigInt(x.nl)|BigInt(x.aff))&~1n))!==110)throw Error("span");
```

## Independent check of the 16-probe identity

The following subset DP uses two bitplanes to add path counts modulo four simultaneously on all 1,024 labelled cores. It does not use the odd-cycle expansion to validate the contrast. The strong wrapper leaves this particular bit unchanged, as in the source bank.

```js
const direct=Q=>{
const N=9,n=5,K=1024,F=(1n<<1024n)-1n, dirs=Array.from({length:N},()=>Array(N).fill(0n));let bit=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
let a=0n;for(let x=0;x<K;x++)if(x>>bit&1)a|=1n<<BigInt(x);dirs[i][j]=a;dirs[j][i]=a^F;bit++;}
for(let i=n;i<N;i++)for(let j=i+1;j<N;j++)dirs[i][j]=F;
for(let i=0;i<n;i++)for(let j=n;j<N;j++)if(Q>>(i*4+j-n)&1)dirs[i][j]=F;else dirs[j][i]=F;
const E=Array(N*(1<<N)).fill(0n),H=E.slice();
for(let j=0;j<N;j++) E[(1<<j)*N+j]=F;
for(let s=1;s<1<<N;s++)for(let i=0;i<N;i++){
const r=s*N+i,l=E[r],h=H[r];if(!(l|h))continue;
for(let j=0;j<N;j++)if(!(s>>j&1)&&dirs[i][j]){const a=l&dirs[i][j], b=h&dirs[i][j], t=(s|1<<j)*N+j;H[t]^=b^(E[t]&a);E[t]^=a;}}
let a=0n,b=0n;for(let j=0;j<N;j++){const r=((1<<N)-1)*N+j;b^=H[r]^(a&E[r]);a^=E[r];}if(a!==F)throw Error("nonodd");return b;};
let h=0n;for(let U=794880;;U=(U-1)&794880){h^=direct(16912|U);if(!U)break;}
let notArc=0n;for(let i=0;i<1024;i+=2)notArc|=1n<<BigInt(i);
if(h!==notArc)throw Error("XOR identity");
```
