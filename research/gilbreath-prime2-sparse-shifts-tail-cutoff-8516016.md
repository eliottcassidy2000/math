# Sparse non-dyadic shifts put 737 guaranteed odd drivers beyond depth 8,516,015

Use exactly Riemann’s [actual prime prefix through 151,420,231](https://github.com/eliottcassidy2000/math/blob/d037c590b7e8fee9345ff85fa8bce6935b614a38/research/gilbreath-prime2-deep-anchor-65536-double-weight.md), which contains 8,519,679 half-gaps from prime 3. By giving up width in the final aligned block, a **non-power-of-two** difference order can cut out much more of the shallow edge. The same prefix then forces at least **737 odd drivers at or beyond depth 8,516,016** on every later right edge, including all positive-integer completions. In the exact reverse-fold test no earlier driver of height at most **738** can dominate. This cutoff reaches 70,064 levels deeper than the previous listed cutoff at depth 8,445,952, while guaranteeing less mass. It is a complementary bound, not something to add to the [deeper mass census by itself](https://github.com/eliottcassidy2000/math/blob/f99ad96caf38081f63f8b14036f90e7718ae42f3/research/gilbreath-deep-three-block-pascal-and-finite-phase-lemma.md).

## Trade width for a sparse shift without buying more primes

Let b_i=(half-gap i mod 2), Δ=1+E, and let N be the count of known half-gaps. For any integer D≥0,
```
(Δ^D b)_i = XOR_(j ⊆ D) b_(i+j).
```
The binary containment j⊆D follows by expanding the factors (1+E^(2^k)) over the set bits k of D. It takes 2^popcount(D) fixed slices, not D+1. The depth-j right edge of this transformed tape is exactly the parity at depth D+j of the untransformed edge, by composition of difference operators.

For a power-of-two aligned width P we need 2P−1 known bits after taking the difference. Choose D=N−2P+1, using the same prime prefix at every width. As in [Lagrange’s aligned weight argument](https://github.com/eliottcassidy2000/math/blob/35c55b9abeb172349f3e93684cfe26901af2d2be/research/gilbreath-prime2-deep-dyadic-difference-weight-anchor.md), every later endpoint aligns one of the P full blocks. Transform that block by the low-digit Pascal inverse. A nonzero bit in lane r certifies an odd driver in that lane at depth at least D+r; different lanes cannot spend the same driver. To certify depth D+t minimize the number of nonzero lanes r≥t across all alignments. Since only the known prefix enters, this is an unconditional statement about every continuation of that prefix.

## Exact depth-versus-mass table

The tail column gives a verified depth, not necessarily the last possible depth in its row. For the P=2,048 row the last possible cutoff for this exact one-block statistic was located bit by bit: at t=432 the minimum is 737, while at t=433 it drops to 736. That is not a counterexample to a stronger bound on actual drivers; it only prices this statistic.
```
    P       D       slices    count ≥D      depth with ≥737 odds
65536   8388608         2         32196        8452480
32768   8454144         4         15976        8485248
16384   8486912         8          7924        8501664
 8192   8503296        16          3904        8509824
 4096   8511488        32          1941        8513952
 2048   8515584        64           958        8516016
 1024   8517632       128           456            —
```
Here the respective shifts have the simple form 2²³+2¹⁷−2P. At the P=2,048 critical cutoff the minimizing alignment is 662. Within any setting where the cap of 738 on half-gaps is separately known to bound all preceding drivers, this excludes lower-gate crossings all the way up to (but not including) depth 8,516,016. It does not assert that cap at all future primes. Also, following the [two-append comparison](https://github.com/eliottcassidy2000/math/blob/f41751c5550fa504ac8882206b58c914b3089701/research/gauss-gilbreath-two-append-matching-veto.md), an old driver in that height range through depth 8,516,014 cannot create a new lower gate at its position after a locally successful first append: its next neighbor pays the one-step loss. Integer folds, actual prime gaps, and the leading conjecture have not been replaced by parity.

The guarded-computation atlas separates a sufficient checkpoint from indefinitely renewing it. Three fresh archive routes: [April tournament subset convolution](https://github.com/eliottcassidy2000/math/commit/52ea1bd6d97c1b2c57364c054c3aeb8fcda91b76) suggested sparse subset enumeration, not the shift rule; [August phase-normalized cut duality](https://github.com/eliottcassidy2000/math/blob/9aea41c14a6e77b008c9851edb7d46868e8bdda4/01-canon/theorems/THM-3518-ufull-all-role-phase-normalized-dual-contraction-and-cut-cycle-certificate.md) suggested accounting for the same phase rather than independent alignments; [November crossing-tournament parity code](https://github.com/eliottcassidy2000/math/blob/2e1c8a179a5a842817ef5a19d8bd25b29aeb5686/05-knowledge/results/session159_constructions_20261103/parity_code/NOTE.md) motivated a bit-sliced replay without using its path-count identities.

## Exact replay

The packed update for sliding one position is independently checked at three alignments in each row. Only the P=2,048 row needs the final subword audit to locate the 737-to-736 crossing.
```js
function run(){
 const D0=1<<23,N=D0+(1<<17)-1,X=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+1)),z=new Uint8Array((X>>4)+1),b=new Uint8Array(N);
 const mark=x=>z[x>>4]&(1<<((x>>1)&7));
 for(let p=3;p*p<=X;p+=2)if(!mark(p))for(let v=p*p;v<=X;v+=2*p)z[v>>4]|=1<<((v>>1)&7);
 let n=0,last=3;
 for(let p=5;p<=X&&n<N;p+=2)if(!mark(p)){b[n++]=((p-last)>>1)&1;last=p;}
 if(n!==N)throw Error("cap");
 const pop=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;};
 const tr=u=>{for(let d=1;d<u.length;d*=2)for(let j=0;j<u.length;j++)if(j&d)u[j]^=u[j^d];return u;};
 const out=[];
 for(const P of [65536,32768,16384,8192,4096,2048,1024]){
  const d=N-2*P+1,g=new Uint8Array(2*P-1);
  let count=0;
  for(let j=d;;j=(j-1)&d){
   for(let k=0;k<g.length;k++)g[g.length-1-k]^=b[k+j]; count++;
   if(j===0)break;
  }
  const A=tr(g.slice(0,P)),W=new Uint32Array(P/32);A.forEach((x,i)=>W[i>>>5]|=x<<(i&31));
  const opts=Array.from({length:P/32},()=>[Infinity,-1]); const fine=Array.from({length:32},()=>[Infinity,-1]);
  for(let s=0;s<P;s++){
   let v=0;for(let i=W.length-1;i>=0;i--){v+=pop(W[i]);if(v<opts[i][0])opts[i]=[v,s];}
   if(P===2048){
    let tail=0;for(let p=416;p<P;p++)tail+=(W[p>>>5]>>>(p&31))&1;
    for(let k=0;k<32;k++){if(tail<fine[k][0])fine[k]=[tail,s];tail-=(W[(416+k)>>>5]>>>((416+k)&31))&1;}
   }
   if(s===0||s===P-1||s===P>>1){const u=tr(g.slice(s,s+P));for(let i=0;i<P;i++)if(u[i]!==((W[i>>>5]>>>(i&31))&1))throw Error("sliding");}
   if(s===P-1)break;
   const hi=((W.at(-1)>>>31)^g[s]^g[s+P])&1;
   for(let i=0;i<W.length-1;i++)W[i]^=(W[i]>>>1)|(W[i+1]<<31);
   W[W.length-1]=((W.at(-1)^(W.at(-1)>>>1))&0x7fffffff)|(hi<<31);
  }
  const lastCut=opts.findLastIndex(x=>x[0]>=737);
  out.push({fine:P===2048?fine:undefined,d,P,count,at0:opts[0],atHalf:opts[P/64],cert738:lastCut<0?null:[d+32*lastCut,...opts[lastCut]],end:d+P});
 }
 return {N,last,out};
}
const x=run(), y=x.out.find(t=>t.P===2048);
if(x.N!==8519679||x.last!==151420231||y.d+432!==8516016||
 String(y.fine[16])!=="737,662"||String(y.fine[17])!=="736,662"||
 x.out.map(z=>z.at0[0]).join()!=="32196,15976,7924,3904,1941,958,456")throw Error(JSON.stringify(x));
console.log(x);
```
