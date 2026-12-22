# Quadratic derivative receipts pay the genuine 135-entry Gilbreath spill in 15 blocks

2026-12-22. Extend Parmenides's genuine prime-gap spill bound and [Neményi's exact Pascal-tail compression](https://github.com/eliottcassidy2000/math/blob/76cc2ad8c8e325171820c8dfe3b6e49bd40aba61/research/nemenyi-gilbreath-local-cap-eight-label-safety-pascal-tail-compression.md). This is a local certificate on actual prime data, not an infinite uniform-width bound.

## 1. All-size support bound by a quadratic derivative

Let f:F2^k→F2 be the Boolean parity polynomial of a named block of an old binary right diagonal. Choose any set S of t coordinate directions. The iterated derivative g=Δ_S f, regarded on the quotient F2^(k−t), is the XOR of each S-subcube. Hence
    wt(f) ≥ wt(g).
If g=1 identically this is Parmenides's inclusion-maximal-monomial receipt, paying 2^(k−t) ones. More generally, if g is quadratic (possibly affine or constant), let B(x,y)=g(x+y)+g(x)+g(y)+g(0) have rank 2r. Squaring the Walsh sum and translating gives
    |Σ_x (−1)^g(x)| ≤ 2^(k−t−r).
Indeed its square equals 2^(k−t) Σ_(a∈rad B) (−1)^(g(a)+g(0)); the radical sum is either zero or its full cardinality. Therefore, uniformly in the unknown affine phase,
    wt(f) ≥ 2^(k−t−1)(1−2^(−r)).
At rank4 this pays 3/2 times the simple degree bound for a quadratic derivative; rank6 pays 7/4, and so on. The sign is essential if an exact rather than lower weight is required. Choose a symplectic basis u_i,v_i of the nondegenerate part and a basis of the radical. If the linear phase on the radical is nonzero then the Walsh sum is zero. Otherwise its sign is
    (−1)^(g(0)+Σ_i (g(u_i)+g(0))(g(v_i)+g(0))),
and its magnitude 2^(k−t−r).
All these tests are literal named bits or parity linear functionals of the old raw mod4 data after Pascal transport. We are not claiming that a whole quadratic receipt costs one physical raw-data read.

## 2. Exact local spill and support evidence

Sieve genuine primes through 15,204,131. Among odd-prime labels from 3, zero-based prime index is 983014. The preceding five normalized gaps are 6,2,3,7,77. Form the ordinary right diagonal for normalized half-gaps and add the final gap77. The old last value above1 is at depth4. The updated depth5 value is60. The old entries at depths5,...,139 are all binary and include exactly59 ones; the new diagonal first returns to ≤1 at depth140. Thus the spill length135 and consumed59 ones reported by Parmenides are independently reproduced. The old-tail entries at any depth≤140 depend on at most the last141 raw gaps; using a 600-gap local replay is sufficient without any assumption on ancient rows.

Three literal rank4 old-tail blocks of length16 start at depths28,71,83. Their weights are 6,6,10 respectively. Their Walsh sums are +4,+4,−4. So simply recording parity and degree would read their lower weight as4; the alternating-rank receipt improves that to6, and the sign tells us the third block contains10. These are not manufactured Boolean controls.

## 3. Sharp block-certificate cost in this finite packet class

Allow a receipt on a contiguous block of length a power of two, starting at any depth, provided an iterated coordinate derivative is of degree at most2 and its exact quadratic weight is certified. Its lower bound for the block is that derivative weight. Select disjoint receipts within [5,140); omit the remaining depths. To pay the required59, the selected lower bounds must sum to59, since the actual total is59. Thus every selected block must be tight and all omitted entries must be zero. This gives an exact shortest path / backwards DP: skip a zero, or consume a dyadic-size block with a tight allowed receipt, paying one. This DP exhausts the stated certificate family, not arbitrary Boolean or raw-data certificates.

The optimal receipt count is:
- constant-one derivatives only (maximal monomial certificate type): **21**;
- quadratic or affine blocks without derivatives: **18**;
- arbitrary coordinate derivatives with quadratic residual: **15**.

Here is one optimal 15-packet bank. S is the bit mask of differentiated directions (zero means no derivative). The final column is the signed Gauss sum on the quotient block; the weight is exact there and therefore supplies the indicated lower bound for the physical block.
| start | block length | S | polar rank | paid ones | Walsh |
|---:|---:|---:|---:|---:|---:|
|5|8|0|0|4|0|
|13|8|0|2|4|0|
|21|16|1|2|4|0|
|39|2|0|0|2|−2|
|41|8|0|2|6|−4|
|51|8|2|2|3|−2|
|59|32|16|4|10|−4|
|91|4|0|2|3|−2|
|96|8|0|2|6|−4|
|104|4|0|2|3|−2|
|109|4|0|2|3|−2|
|115|8|0|2|4|0|
|124|4|0|2|3|−2|
|128|4|0|0|2|0|
|132|8|0|2|2|4|

Total paid 59. In particular the 32-cell block at depth59 uses a derivative along its most significant local bit, producing a 16-entry rank4 function of weight10. These are positive-count receipts and need no lower-bound contribution from omitted zeros. Via the exact monotone spill decrement rule, they certify cooling by depth140.

## 4. Standalone deterministic replay
The code reconstructs the local integer triangle, computes exact quadratic weights by symplectic elimination (not floating Walsh), and tests all dyadic block starts and derivative direction subsets. All quadratic evaluations are cross-checked against direct count. To compare the three cost regimes, replace the indicated acceptance test with the commented restrictions.
```js
const limit=15204131,flag=new Uint8Array(limit+1);for(let i=2;i*i<=limit;i++)if(!flag[i])for(let j=i*i;j<=limit;j+=i)flag[j]=1;
let p=[];for(let i=3;i<=limit;i+=2)if(!flag[i])p.push(i);if(p.at(-1)!==limit)throw Error("target");
let gaps=p.slice(1).map((x,i)=>(x-p[i])/2),D=[];
for(let j=p.length-1-600;j<p.length-2;j++){let z=[gaps[j]];for(let t=1;t<=D.length;t++)z[t]=Math.abs(z[t-1]-D[t-1]);D=z}
let Z=[gaps.at(-1)],last=D.findLastIndex(x=>x>1);for(let t=1;t<=D.length;t++)Z[t]=Math.abs(Z[t-1]-D[t-1]);let end=Z.findIndex((x,j)=>j>last&&x<=1),start=last+1;
function pop(x){let n=0;while(x){x&=x-1;n++}return n}
function certificate(f){let k=Math.log2(f.length),a=f.slice();for(let i=0;i<k;i++)for(let x=0;x<a.length;x++)if(x>>i&1)a[x]^=a[x^(1<<i)];if(a.some((v,x)=>v&&pop(x)>2))return null;
function g(x){let z=0;for(let y=x;;y=(y-1)&x){z^=a[y];if(!y)break}return z}
let g0=a[0],B=(x,y)=>g(x^y)^g(x)^g(y)^g0;
let basis=Array.from({length:k},(_,i)=>1<<i),rank=0,sign=g0;
for(;;){let pair=null;for(let i=0;i<basis.length;i++)for(let j=i+1;j<basis.length;j++)if(B(basis[i],basis[j])){pair=[i,j];break}if(!pair)break;let [i,j]=pair,u=basis[i],v=basis[j];sign^=(g(u)^g0)&(g(v)^g0);basis=basis.filter((_,l)=>l!==i&&l!==j).map(w=>w^(B(w,v)?u:0)^(B(w,u)?v:0));rank+=2}
let walsh=basis.some(w=>g(w)!==g0)?0:(sign?-1:1)*2**(k-rank/2),weight=(f.length-walsh)/2;
if(weight!==f.reduce((s,x)=>s+x,0))throw Error("Gauss mismatch");
return {rank,weight,walsh,degree:Math.max(...a.flatMap((v,i)=>v?[pop(i)]:[]),-1)}}
function derivativeCert(f){let n=f.length,k=Math.log2(n),target=f.reduce((s,x)=>s+x,0);if(!target)return null;for(let s=0;s<n;s++){let rem=((n-1)^s),sub=[];for(let z=0;z<n;z++)if(!(z&s)){let w=0;for(let y=s;;y=(y-1)&s){w^=f[z|y];if(!y)break}sub.push(w)}let a=certificate(sub);// For constant-one receipts additionally require a.degree===0.
// For ordinary quadratic blocks additionally require s===0.
if(a&&a.weight===target)return {...a,s,derivative:pop(s)}}return null}
let dp=Array(end+1).fill(Infinity),ch=[];dp[end]=0;for(let i=end-1;i>=start;i--){if(!D[i]){dp[i]=dp[i+1];ch[i]={n:1,weight:0}}for(let n=1;n<=end-i;n*=2){let z=derivativeCert(D.slice(i,i+n));if(z&&z.weight&&1+dp[i+n]<dp[i]){dp[i]=1+dp[i+n];ch[i]={n,...z}}}}let parts=[];for(let i=start;i<end;){let z=ch[i];if(z.weight)parts.push({i,...z});i+=z.n}return{cost:dp[start],parts};
```

Three older archive routes:
- [Tournament c3-parity Clifford Gauss sum, session S22](https://github.com/eliottcassidy2000/math/commit/0cd0a23e2c160d29308308aa6af9f95f43396300): the actual rank of a Boolean quadratic, not the number of its tile variables, gives the Walsh amplitude. The same rank mechanism now prices tail support.
- [Filtered Boolean quadratic overlap elimination](https://github.com/eliottcassidy2000/math/commit/f6024c7dff26f3ea7b811626070abd0f08efd332): preserve the real quadratic pair structure under symplectic pivots. Our actual parity polynomial differs from its square-zero ring carrier; we transfer only the elimination mechanism.
- [Rule30 universal seven Nim weights and four-bit block lifting](https://github.com/eliottcassidy2000/math/commit/20ca1c8955cbce0dac98c03562dacb2e53591efe): local alternating-radical tests can give a literal block certificate without extrapolating that the center orbit is random. Here independent disjoint block receipts suffice to pay an actual named spill.

The next analytic problem is obtaining these derivative certificates from prime adjacency at growing depths, not merely showing they compress a known finite parity tail. No proof of Gilbreath is claimed.
