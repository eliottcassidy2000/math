# Sharp million-gap cutoffs for one wrong raw gap or prime ending

Take the actual prime prefix from 3 through 16,290,089, with 1,048,576 half-gaps. Use the [verified cap 77 and binary reset at row 146](gilbreath-million-gap-coarse-parity-renewal-368-and-219-driver-certificates.md), and the same two-cap sufficient test: count at least 76 ones in the named drivers r=146 through K−1. In the convention that every endpoint j≥K gets a full K-bit preceding window, the exact shortest lengths with one arbitrary wrong raw report are:

| Raw report model | K−1: worst count | Sharp K: worst count | Endpoint j, error offset |
|---|---:|---:|---|
| Half-gap parity | 387: 75 | **388: 76** | 605111, 259 |
| Prime mod-4 ending | 381: 75 | **382: 76** | 33858, 260 |

The first row reads K raw half-gap bits; the second reads K+1 prime endings for the same K-position driver window. Endpoints j<K are covered by the earlier clean wall verification. The two worst witnesses adjoin the prime pairs 9,043,079→9,043,081 and 399,989→400,009 respectively. Direct scalar submask summation reproduces all four displayed scores. The two models are not nested: a prime-ending error normally toggles two adjacent raw gap parities together, not an arbitrary single gap parity. On this panel the adjacent mask overlap makes the prime-ending test cheaper.

This sharpens the [million-panel 400-position ending bound](https://github.com/eliottcassidy2000/math/blob/487328859562f3ad0379ca81f752da2677fa553b/research/euclid-gilbreath-dyadic-zero-band-raw-ending-edit-distance.md) and complements the [512-position two-raw-error margin](gilbreath-million-diagonal-raw-parity-affine-and-two-error-robustness.md) and the [smaller-panel sharp fault cutoffs](heraclitus-gilbreath-signed-pascal-gap-and-prime-ending-faults.md).

## Signed tensor read and replay

Let e_r be the clean driver parity. Give it weight 2e_r−1 at r≥146, zero before. The loss from flipping preceding gap offset k is D_k, the upper zeta sum of these weights over r containing k as a submask. A prime-ending flip at offset k is D_(k−1)+D_k−2D_((k−1) OR k), with a single term at the two window endpoints. The OR term subtracts twice the overlap because the two incidence masks combine by XOR. Thus every permitted perturbation is counted exactly. Taking minimum over all endpoints and all allowed flips gives the table. The fixed witness also excludes all shorter windows: restricting it never adds surviving ones, and an error outside a shorter window is simply absent.

The following bit-sliced replay uses one BigInt plane for 32,768 endpoints. Integer add/subtract is Boolean carry arithmetic in ten planes; the final nonnegative counts fit. No sample or independent-driver assumption enters. This is a finite statement about resilience of the parity count on the actual specified tape with its separately known cap/reset. It does not establish that a fixed reset or a fixed read window can work on future primes.

```js
const run=function(K,mode,R=146,limit=16290089){const sieve=new Uint8Array(limit+1),p=[];for(let n=3;n<=limit;n+=2)if(!sieve[n]){p.push(n);if(n*n<=limit)for(let x=n*n;x<=limit;x+=2*n)sieve[x]=1}
const a=new Uint8Array(p.length-1);for(let i=0;i<a.length;i++)a[i]=((p[i+1]-p[i])/2)&1;
const A=new Int16Array(512);for(let k=0;k<K;k++)for(let r=R;r<K;r++)if((k&r)===k)A[k]++;
let min=1e9,witness=null,clean=1e9;const B=32768,Z=0n;
function firstBit(x){const w=(x&-x).toString(16);return 4*(w.length-1)+Math.log2(parseInt(w[0],16))}
for(let j=K;j<a.length;j+=B){const end=Math.min(j+B,a.length),start=j-K,raw=[];for(let i=start;i<end-1;i+=4){let nib=0;for(let d=0;d<4;d++)if(i+d<end-1)nib|=a[i+d]<<d;raw.push(nib.toString(16))}
let v=BigInt("0x"+raw.reverse().join(""));const M=(1n<<BigInt(end-j))-1n,offset=BigInt(K-1),W=Array.from({length:512},()=>Array(9).fill(Z));
for(let r=0;r<K;r++){if(r>=R)W[r][0]=(v>>offset)&M;v^=v<<1n}
for(let d=1;d<512;d*=2)for(let b=0;b<512;b+=2*d)for(let t=b;t<b+d;t++){const P=W[t],Q=W[t+d];let c=Z;for(let i=0;i<9;i++){const x=P[i],y=Q[i],u=x^y;P[i]=u^c;c=(x&y)|(u&c)}}
function plus(X,Y,minus=false){const H=[];let c=minus?M:Z;for(let i=0;i<10;i++){const x=X[i]??Z,y=(Y[i]??Z)^(minus?M:Z),u=x^y;H[i]=u^c;c=(x&y)|(u&c)}return H}
function sh(V){return [Z,...V]}
function cast(w){return Array.from({length:10},(_,i)=>(w>>i&1)?M:Z)}
const D=Array.from({length:K},(_,k)=>plus(cast(A[k]),sh(W[k]),true));
function update(k,H){let pool=M,v=0;for(let i=9;i>=0;i--){const q=pool&(M^H[i]);if(q)pool=q;else{pool&=H[i];v+=2**i}}if(k<0)clean=Math.min(clean,v);if(v<min){min=v;witness=[j+firstBit(pool),k]}}
update(-1,Array.from({length:10},(_,i)=>W[0][i]??Z));
if(mode==='gap'){for(let k=0;k<K;k++)update(k,plus(W[0],D[k]));}else{
update(0,plus(W[0],D[0]));update(K,plus(W[0],D[K-1]));
for(let k=1;k<K;k++){
  const m=(k-1)|k;const jo=m<K?D[m]:[];
  update(k,plus(plus(W[0],plus(D[k-1],D[k])),sh(jo),true));
}}
}return {K,R,min,clean,witness,last:p.at(-1),N:a.length}};
const rows=[run(387,"gap"),run(388,"gap"),run(381,"ending"),run(382,"ending")];
if(rows.map(x=>x.min).join()!=="75,76,75,76")throw Error(JSON.stringify(rows));
console.log(rows);
```