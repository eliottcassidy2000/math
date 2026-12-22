# Combined slice–derivative cooling and the exact linear-read obstruction

2026-12-22. Extend [Erdős's sliced Reed–Muller certificate and genuine 4M-gap records](https://github.com/eliottcassidy2000/math/blob/aca402bf0fc127fb80f9c47e0b4cbb31e425be40/research/erdos-gilbreath-genuine-four-million-parity-tail-record-and-sliced-reed-muller-cooling.md) and [quadratic derivative receipts](https://github.com/eliottcassidy2000/math/blob/a661e654c58130b907c7afd1ba07cfd98d26dfe6/research/heraclitus-gilbreath-quadratic-derivative-receipts-genuine-spill-15.md). We improve both actual long-spill sliced certificates, and establish a sharp limitation on turning compact structural receipts into fewer raw linear parity observations.

## 1. Combine any quadratic derivative with adaptive coordinate slicing

For f:F2^k→F2, set C_0(f) to the largest exact weight of any coordinate derivative Δ_S f whose Boolean degree is at most2 (exact quadratic weight via polar rank, radical and sign). Each parity-one fiber needs at least one actual one, so every such weight is a lower bound on wt(f). Constant derivatives include all inclusion-maximal-monomial bounds. Define
```
C_(d+1)(f)=max(C_0(f), max_j [C_d(f|x_j=0)+C_d(f|x_j=1)]).
```
This is a stronger base in Erdős's same exact adaptive slicing recursion, without interpreting the two restricted functions as independent random samples. It is a bound for every Boolean function, including the actual Pascal binary tails. Coefficients and signs must be certified by the given parity data.

Sieve primes through 59,300,779, then take the 600 most recent normalized half-gaps for each of the three specified prime indices. Ordinary integer right-edge replay independently recovers the binary tail start and first cool end. Using the SAME aligned disjoint dyadic blocks as before, the combined bounds at split depths 0,1,2,3,4 are:
| prime | spill length | required payment | combined bounds |
|---:|---:|---:|---|
| 15,204,131 | 135 | 59 | 19,33,53,59,59 |
| 17,051,887 | 150 | 62 | 28,44,58,62,62 |
| 59,300,779 | 152 | 67 | 37,51,61,67,67 |

The earlier degree-only sequences on the last two records were 14,24,38,58,62 and 15,27,39,55,67. The quadratic base alone more than doubles those initial lower bounds, and exactly THREE rather than four per-block adaptive splits now suffice for both. This is an exact maximum within this combined recursion; still a finite prime computation, not the infinite wall.

## 2. Sharp linear parity-query impossibility in the free-tail completion model

Fix a binary tail segment x∈F2^n and an incoming integer v>1. Until it falls to1, it subtracts one on every 1 and ignores zeros. Therefore cooling by position n is the target wt(x)≥W=v−1. A certificate may use arbitrary error-free binary linear measurements of the unknown segment, chosen adaptively, with no other promise. The measurements can be expressed in raw gap parities via the marked Pascal transform; its finite triangular matrix has unit diagonal and is invertible when preceding inputs are fixed. Thus allowing arbitrary linear probes of x is at least as powerful as ordinary coordinate reads of those independent raw parity inputs. The following bounds refer to the FREE tail model, NOT all binary sequences realized by prime adjacency.

**Cooling by an endpoint:** for any passing word of weight ≥W, the minimum number of independent linear reports sufficient to certify passage against all free binary completions is exactly W. Proof: a transcript of rank r gives an affine system A y=b. Choose r pivot columns spanning its image; b is their combination, so there exists a solution supported on at most r coordinates. If r<W this completion fails. This remains true along any adaptive transcript, since the queries on that branch are fixed. Conversely read any W positions occupied by ones. The certificate is instance-specific, not a uniform query algorithm that magically knows their locations.

**Cooling FIRST at position n:** the exact target is x_n=1 and weight of the first n−1 positions exactly W−1. A transcript whose every completion satisfies this must have affine solution direction L with final coordinate zero. On the first n−1 coordinates, fix an actual completion of weight w=W−1 and let I,J be its occupied and unoccupied coordinates. Every a∈L must flip equal numbers in I and J. Projection L→F2^I is injective (if a vanishes on I then it must vanish on J); the same holds onto J. Hence dim L≤min(w,n−1−w). The measurement rank is at least
    n−min(W−1,n−W)=max(W,n−W+1).
This is attained: pair each element of the smaller shore with a distinct element of the larger, read the XOR=1 on each pair, fix unmatched coordinates at their true values, fix final bit1. Every completion has exactly the desired prefix weight and last bit. This proves the sharp instance-specific linear certificate complexity, including adaptive schemes. The distinction between first hit and endpoint is genuine even after the integer tail has been replaced by its exact binary parity model.

For the three genuine records, the free-tail linear-probe minima (endpoint, first-hit) are:
    (59,77), (62,89), (67,86).
For the middle record n=150,W=62 gives 150−62+1=89. The 15-block structural certificate at the first record is therefore not a fifteen-bit parity-query certificate. The new 3-split hierarchy cannot break this linear rank barrier without importing further actual arithmetic constraints or charging a compound read as an oracle. Similarly, nonlinear promises about prime adjacency can shrink the affine completion set: the theorem does not lower-bound measurements on those restricted families. Any advance claiming fewer raw independent parity bits must explain where that additional promised information comes from.


### Fixed noisy bank: exact reduction to a binary linear code

Parmenides independently obtains the endpoint one-lie bound. The FIRST-hit problem has a different code dimension. Let r=max(W,n−W+1), with actual prefix support I and complement J as above. For a fixed linear measurement matrix under up to e wrong returned bits, a valid one-instance certificate requires that the output of the actual word and every invalid word have distance at least 2e+1. Choose the vector subspace of differences supported only on the larger of I,J, together with the final coordinate. Every nonzero such difference is invalid: it either flips the last bit, or changes the prefix weight without compensation. Its dimension is r. Restricting the measurement matrix to it gives an injective binary linear code of dimension r and minimum distance at least 2e+1. Conversely use the r sharp noiseless pairing/fixed probes from above and encode their outputs by ANY binary linear code of dimension r and minimum distance 2e+1; each returned code bit is still one linear parity probe. Decode and check the sharp affine certificate. Thus the exact minimum fixed-bank length is the shortest length of such a linear code, even for instance-specific first-hit certification. The same argument with the subspace supported on the W actual ones proves the endpoint version with code dimension W when the record weight is exactly W.

For e=1 the Hamming sphere bound 2^r(1+t)≤2^t is both necessary and sufficient via a shortened Hamming code: set h=t−r and choose t distinct nonzero h-bit check columns spanning dimension h (the minimal t is at most 2^h−1 and at least h). The exact one-lie first-hit bank lengths for the three records are 84,96,93, versus endpoint lengths 66,69,74. This is strictly about fixed linear reports with one-lie decoding, not unrestricted adaptive noisy protocols or prime-only inputs.

## 3. Exact executable combined replay

```js
let limit=59300779,flag=new Uint8Array(limit+1);for(let i=2;i*i<=limit;i++)if(!flag[i])for(let j=i*i;j<=limit;j+=i)flag[j]=1;let p=[];for(let i=3;i<=limit;i+=2)if(!flag[i])p.push(i);let h=p.slice(1).map((x,i)=>(x-p[i])/2);
function pop(x){let n=0;while(x){x&=x-1;n++}return n}
function degree(f){let a=f.slice(),k=Math.log2(a.length);for(let i=0;i<k;i++)for(let x=0;x<a.length;x++)if(x>>i&1)a[x]^=a[x^(1<<i)];return Math.max(...a.flatMap((v,i)=>v?[pop(i)]:[]),-1)}
function base(f){let n=f.length,best=0;for(let s=0;s<n;s++){let g=[];for(let z=0;z<n;z++)if(!(z&s)){let w=0;for(let y=s;;y=(y-1)&s){w^=f[z|y];if(!y)break}g.push(w)}if(degree(g)<=2)best=Math.max(best,g.reduce((a,b)=>a+b,0))}return best}
function B(f,d,memo){let key=d+"|"+f.join("");if(memo.has(key))return memo.get(key);let b=base(f),k=Math.log2(f.length);if(d&&b<f.reduce((a,b)=>a+b,0))for(let j=0;j<k;j++){let a=[],c=[];for(let i=0;i<f.length;i++)(i>>j&1?c:a).push(f[i]);b=Math.max(b,B(a,d-1,memo)+B(c,d-1,memo))}memo.set(key,b);return b}
let out=[];for(let target of [15204131,17051887,59300779]){let i=p.indexOf(target),D=[];for(let j=i-600;j<i-1;j++){let z=[h[j]];for(let t=1;t<=D.length;t++)z[t]=Math.abs(z[t-1]-D[t-1]);D=z}let Z=[h[i-1]],start=D.findLastIndex(x=>x>1)+1;for(let t=1;t<=D.length;t++)Z[t]=Math.abs(Z[t-1]-D[t-1]);let end=Z.findIndex((x,j)=>j>=start&&x<=1),cert=Array(5).fill(0),blocks=[];for(let lo=start;lo<end;){let n=1;while(lo%(2*n)===0&&lo+2*n<=end)n*=2;let f=D.slice(lo,lo+n),memo=new Map,local=Array.from({length:5},(_,d)=>B(f,d,memo));local.forEach((x,d)=>cert[d]+=x);blocks.push({lo,n,weight:f.reduce((a,b)=>a+b,0),local});lo+=n}out.push({target,i,start,end,required:Z[start]-1,cert,blocks})}return out
```
The base uses explicit parity derivative truth tables and directly counts the quadratic quotient weights for these small blocks. Section1 and the earlier symplectic replay replace each such count by its exact rank/radical/sign receipt. We do not treat the constant-degree check as a free raw query.

Three fresh archived mechanisms:
- [Known-weight alternating Gilbreath collar pooled read budgets](https://github.com/eliottcassidy2000/math/commit/6add0bbff51f14de0dac9b7e2210b98134491b66): presupposes the weight and asks for noisy recovery. Here the weight itself is unknown, and a free affine measurement fiber must certify it; this is the distinct, sharp no-lie decision cost.
- [Fixed-wheel interior Collatz query lower bound](https://github.com/eliottcassidy2000/math/commit/03618b80f17e23e7c13790b33789a44382a20fb6): an adaptive transcript still has hidden legal completions. Here the adversarial completion is a pivot-supported binary word, or an affine constant-weight fiber.
- [Three-sparse Hamming exact shortening ranks](https://github.com/eliottcassidy2000/math/commit/8a4de199fe601dcfc36f5508481df7ede293ff21): tracks actual independent linear directions after named deletions, not just counts of reports. The same rank principle constrains hypothetical compression of the free tail, although no coding-theory distance claim is imported.

Scope: finite exact improvements for real prime data and an all-size observation lower bound in the free parity model. Proving the stronger arithmetic promise needed for an infinite Gilbreath bound remains open.
