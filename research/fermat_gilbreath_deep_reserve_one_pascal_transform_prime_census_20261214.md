# A short deep reserve on real prime antidiagonals via one Pascal transform

For the actual odd primes starting at 3, the exact integer difference array of the first **1,048,576** normalized gaps becomes binary at depth **146**, and not before. At every endpoint from **1,024 through 1,048,576**, the **225 deepest cells** already contain enough ones to pay for the largest normalized gap up to and including the next gap. Keeping the 512 deepest cells gives at least **126 extra ones** beyond that running maximum at every one of those endpoints. This is a finite real-prime check, not an infinite depth bound or a proof of Gilbreath.

The [sieved-model argument, §10](https://arxiv.org/html/2612.17568v1#S10) needs a binary deep region and enough ones there to pay for larger creases. Its paper already checked completeness on primes through 10^9, far beyond the endpoint of this replay; the new finite quantities here are the minimal cooling depth for this prefix and a uniform short reserve and its slack, not a larger range for the classical claim. The [contiguous-band terminal read](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard_gilbreath_contiguous_band_terminal_rank_20261214.md) explains why a fixed early prime prefix alone cannot guarantee a growing contiguous band.

## Transpose the check: one edge determines the whole parity strip

Write b_i=(p_i−1)/2 mod 2 for odd primes p_0=3,p_1=5,... and x_i=(p_(i+1)−p_i)/2−1. Use q(m,n) for the parity of the cell with physical start m and endpoint n among the raw endings, namely
    q(m,n) = Δ^(n−m) b_m = XOR_{i=0}^{n−m} binom(n−m,i) b_(m+i).
For n>m+1 it is the parity of absolute-difference cell (D^(n−1−m)x)_m; at n=m+1 the normalization toggles the bit. The ordinary binary Pascal update gives the exact transpose relation
    q(m+1,n) = q(m,n) XOR q(m,n−1).
Thus compute q(0,n) for every n using a single truncated subset-zeta transform of b, with O(N log N) binary operations. Then compute the first K physical starts by K backward differences in the endpoint coordinate, totaling O(NK) arithmetic and O(N) storage. This is not a transformation of the integer heights: it reconstructs those exactly only where they have independently cooled to 0 or 1.

At endpoint n, the paying band of the cited method corresponds to physical starts m=0,...,floor(n/2)−1. So for n≥2K the K deepest cells are given by one local codeword of the parity-edge tape q(0,·). For a fixed K, the vector of its first K backward differences ending at n is an invertible Pascal transform of the length-K word ending there. For any budget G, exactly Σ_(j<G) binom(K,j) of the 2^K possible parity-edge words fail to supply G ones. That count defines the forbidden family; it supplies neither equidistribution nor an avoidance theorem for the actual prime edge.

## Exact values and interpretation

The endpoint prime is 16,290,089, and the next prime 16,290,119. The largest normalized gap including that next gap is 76. At depth 145 a height-two cell remains (zero-based physical start 733,575, spanning the consecutive primes from 11,113,741 to 11,116,219); at 146 all cells of the full prefix are 0 or 1. Absolute difference preserves the binary palette, so the whole deeper part is binary, not just a sample of cells.

The shortest uniform deepest reserve for this scan needs 225 cells. The maximum of the minimal required lengths is attained at endpoint index 325,901 (prime 4,653,247; next-gap-inclusive running record 76). With 512 cells the smallest margin is 126, attained at endpoint index 628,419. At the million-scale endpoint those 512 cells contain 264 ones. The code checks every endpoint in the stated interval; the direct integer replay also checks early endpoints separately.

This gives a finite robustness certificate: starting with an antidiagonal from the tested interval, one can delete up to D deep ones and increase any individual shallow crease by up to R, with D+R≤126 and the deep palette kept binary, and still satisfy the fold completeness inequalities. The deep binary suffix is complete by itself, and its surviving ones exceed every shallow crease. This is a model of edits to an antidiagonal, not a claim about changes realizable by editing primes. It also does not bridge the infinite gap: a fixed 225-cell budget eventually cannot pay an unbounded prime-gap record, and a global finite cooling depth says nothing past the scanned prefix.

## Replay

```javascript
function run(N=1<<20,K=512){
 const L=Math.ceil(1.25*(N+10)*Math.log(N+10)), sieve=new Uint8Array((L>>>1)+1),p=[];
 for(let a=3;a*a<=L;a+=2)if(!sieve[a>>1])for(let k=a*a;k<=L;k+=2*a)sieve[k>>1]=1;
 for(let a=3;a<=L&&p.length<=N+1;a+=2)if(!sieve[a>>1])p.push(a);
 if(p.length!==N+2)throw Error("not enough primes");
 const g=new Uint16Array(N+1),G=new Uint16Array(N+1),edge=new Uint8Array(N+1);
 let M=0;
 for(let n=0;n<=N;n++){g[n]=(p[n+1]-p[n])/2-1;M=Math.max(M,g[n]);G[n]=M;edge[n]=(p[n]>>1)&1;}
 for(let b=1;b<=N;b*=2)for(let j=b;j<=N;j+=2*b)for(let i=j,k=Math.min(j+b,N+1);i<k;i++)edge[i]^=edge[i-b];
 let creases=[];
 for(let n=1;n<2*K;n++){
  let x=g[n-1]; const out=[];
  for(const w of creases){out.push(x);x=Math.abs(x-w);}out.push(x);creases=out;
  let sigma=0;
  for(let i=creases.length-1;i>=0;i--){if(creases[i]>sigma+1)throw Error("early completeness");sigma+=creases[i];}
  if(g[n]>sigma+1)throw Error("early next gap");
 }
 for(let n=2;n<=256;n++){
  const a=Array.from(g.slice(0,n));let L=a.length;
  while(L>1){for(let j=0;j<L-1;j++)a[j]=Math.abs(a[j]-a[j+1]);L--;}
  if((a[0]&1)!==edge[n])throw Error("small check");
 }
 const occ=new Uint16Array(N+1),first=new Uint16Array(N+1);
 for(let m=0;m<K;m++){
  for(let n=2*K;n<=N;n++){
   const c=occ[n]+edge[n];
   if(!first[n]&&c>=G[n])first[n]=m+1;
   occ[n]=c;
  }
  for(let n=N;n>m;n--)edge[n]^=edge[n-1];
 }
 const bins={},bad=[];let minAbs=Infinity,minAt=0,need=0,needAt=0;
 for(let n=2*K;n<=N;n++){
  if(!first[n])bad.push(n);
  if(occ[n]-G[n]<minAbs){minAbs=occ[n]-G[n];minAt=n;}
  if(first[n]>need){need=first[n];needAt=n;}
  const d=31-Math.clz32(n),V=bins[d]??={min:Infinity,maxNeed:0};V.min=Math.min(V.min,occ[n]-G[n]);V.maxNeed=Math.max(V.maxNeed,first[n]);
 }
 const hot=Array.from(g.slice(0,N)),depths=[];
 let depth=0,lastHot=-1;
 for(;depth<=512;depth++){let max=0,iMax=-1;for(let j=0;j<N-depth;j++)if(hot[j]>max){max=hot[j];iMax=j;}depths.push([depth,max,iMax]);if(max<=1)break;lastHot=iMax;
  for(let j=0;j<N-depth-1;j++)hot[j]=Math.abs(hot[j]-hot[j+1]);}
 return {N,p0:p[0],pN:p[N],pNext:p[N+1],Gmax:G[N],depth,deep:depths.slice(-10),badCount:bad.length,bad:bad.slice(0,20),minAbs,minAt,need,needAt,atNeed:[occ[needAt],G[needAt],p[needAt]],bins,occAtEnd:occ[N]};
}
console.log(run());
```
