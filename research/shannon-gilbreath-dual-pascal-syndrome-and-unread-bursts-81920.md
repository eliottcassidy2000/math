# Dual Pascal syndrome: the minimal missing part of a burst bank

This combines the [Pascal scan](https://github.com/eliottcassidy2000/math/blob/5db47ac04e3f40b427d3629f8c74073552e7f87e/research/gauss-gilbreath-pascal-scan-unmarked-append-certificate.md), [dyadic fiber credit](https://github.com/eliottcassidy2000/math/blob/477dbd910782a00cd911a5e641def9f0f809d22f/research/weil-gilbreath-dyadic-burst-quadratic-fiber-credit.md) and [joint block dependence](https://github.com/eliottcassidy2000/math/blob/5c787f2adaacae5fdc616ddf1ce97df8874b412b/research/euclid-gilbreath-dyadic-burst-uncorrelated-blocks-shared-risk.md). The nondyadic bank has a short exact parity-syndrome description, even for arbitrary (not necessarily quadratic) binary tapes.

## Complementary bank theorem

Let P=2^m and C_t be the span over F2 of the first t Pascal columns on P residues, equivalently monomials with numeric masks i<t. Then C_t^perp=C_(P-t). Indeed the inner product of monomial columns i,j can be odd only if i OR j=P-1; but i+j<=P-2 when i<t and j<P-t. Dimensions sum to P, since the full Pascal evaluation matrix is unit triangular.

Put s=P-t and R=smallest power of two >=s, for s>0. Every dual word has period R. Thus f belongs to C_t exactly if its vector of R fiber XORs z_j=XOR_{i mod R=j} f_i belongs to C_(R-s) at length R. Each such vector has exactly 2^(P-R) preimages. This is a *complete* local-global test, not just a necessary screen.

Suppose c_i(0),c_i(1) are arbitrary costs, for example the numbers of baseline ones and zeros in a driver interval. Let b_i be the cheaper bit, with arbitrary ties, and w_i=|c_i(0)-c_i(1)|. Compute the baseline minimum B=sum_i min(c_i(0),c_i(1)), preferred fiber syndrome z* and fiber penalty w*_j=min_{i mod R=j} w_i. Then

    min_{f in C_t} sum_i c_i(f_i)
      = B + min_{z in C_(R-s)} sum_{j:z_j != z*_j} w*_j.

Proof: any changed fiber XOR needs an odd number of changes, and costs at least its cheapest change; making exactly that change attains it. Distinct fibers are disjoint. If s=0 all bits are free. After reading all P costs, the residual optimization needs only R costs, using the earlier Pascal scan. For the last missing parity column (s=1), the only constraint is total even XOR: if the unrestricted optimum violates the constraint, pay exactly the smallest bias. This can be nonzero even though every proper subset of physical bits is perfectly independent.

The dual minimum distance for s>=1 is exactly 2^(m-floor(log2 s)): all words of C_s have degree <=floor(log2 s), so the standard elementary Boolean degree bound follows by induction on the last variable (if the derivative is nonzero, at least its weight survives across pairs; otherwise duplicate the lower word). The mask 2^floor(log2 s)-1 belongs to C_s and attains the bound. Consequently uniform C_t bits are independent on every set of fewer than that many residues, and not all sets of that size. In particular near a dyadic checkpoint one can have arbitrarily high local independence without joint independence; the omitted constraint occurs on an entire fiber, not on a pair.

For a joint count histogram of any number of intervals use costs as exponent vectors and put W_i(b)=product_l Z_l^c_il(b). Within each fiber compute the two parity generating polynomials by successively multiplying the two-state even/odd registers. The full generating polynomial is the sum over z in C_(R-s) of products of the corresponding fiber polynomials. This outer sum itself uses Gauss's split recursion over the polynomial ring: a repeating pair multiplies equal phases, a free lower half replaces each pair by W_0 V_g + W_1 V_(1 xor g). This gives an O(P)-arithmetic-operation circuit (not an O(P) guarantee for expanded polynomial size). Saturating each exponent at its chosen threshold preserves exact counts of meeting each threshold. Thus the whole joint histogram can use the same phase, without quadraticity; it may still grow exponentially with the number of independent interval thresholds.

## Finite rooted renewals

The original [65,536-gap certificate](https://github.com/eliottcassidy2000/math/blob/594ef5f1141c15264e0d74bef0d0d3d0ecfbcca9/research/shannon-gilbreath-streaming-two-stride-reset-65536.md) guarantees reset at 17081, through prime 821651, with 2^51697 coarse completions. Its initial upper height is 58. After 159 unmarked appends capped at 32, the common frontier is 52608: independent residue flips would give only 5791 live cells, whereas the true nondyadic bank guarantees 5894. The missing 97 columns contribute exactly 103 hits. At 31 appends the single missing global XOR gives three extra hits. At 196 appends the frontier is 65154 and the guaranteed suffix count is 146 (one above all-free flips).

The serial Pascal common-frontier algorithm, run on this prefix and on [Parmenides's new 81,920-gap prefix](https://github.com/eliottcassidy2000/abstract-structures/blob/21d16465ec407b1aca476cb454ed9bda65a4f380/abstract-concepts/gilbreath-streaming-reset-81920-checkpoint.md) (depth 29024, ending at prime 1047131), establishes the following sufficient bounds. Each row gives the half-gap cap, number of completely unread appends, then bound on one additional final half-gap, in the two prefix lengths:

|cap|65536 appends|last cap|81920 appends|last cap|
|---:|---:|---:|---:|---:|
|32|196|31210|210|39279|
|64|189|31356|201|39267|
|128|126|31764|135|39664|
|256|75|31808|81|39819|
|512|41|32057|45|40133|
|1024|21|32263|23|40471|

This is finite and conditional on the listed already certified rooted reset, not an all-scale theorem. Unread appends can be arbitrary positive integers in the caps; no primality or parity reads are used.

## Cross-archive dictionary

* [Witt multi-anchor Hasse carries](https://github.com/eliottcassidy2000/absolute-shtuka/blob/73853dfd7f76ef289c07c19786174c5a1869c403/research/shannon-project11-witt-multi-anchor-hermite-largest-smith-carry.md): the missing comparison is a named nearest-group obstruction rather than each local scalar. Here the full obstruction is a low-residue syndrome.
* [Two residue trees and three-chart matching](https://github.com/eliottcassidy2000/math/blob/c98b6dd338a59878760f19682743cd0d457abd3d/research/shannon-bsd-residue-tree-greedy-two-chart-flow-three-chart-matching.md): the cheapest correction can be selected independently only inside disjoint fibers; a shared quotient can then impose global constraints.
* [Screened-cone primitive ray modulus](https://github.com/eliottcassidy2000/math/blob/462d9993d95648f2a5affd39fe1b0157b225ebbd/research/shannon-gilbreath-screened-cone-exact-primitive-ray-phase-modulus.md): the signed chart retains precisely the relevant projected constraints rather than all possible local data. These are structural parallels, not claims of arithmetic equivalence.

## Replay

The following includes Gauss's earlier interval code for reproducibility, the new complement compression, and 10360 deterministic weighted cost comparisons. The tables are the exact output from budget(N,r,C,1500); its last record is [append count,frontier,suffix minimum,final cap]. 
```js
function encode(N){const P=[],F=new Uint8Array(Math.ceil(2*N*Math.log(2*N)));for(let p=2;p<F.length&&P.length<N+2;p++)if(!F[p]){P.push(p);for(let z=p*p;z<F.length;z+=p)F[z]=1}
let A=new Uint8Array(N),M=0;for(let i=0;i<N;i++){const g=(P[i+2]-P[i+1])/2;A[N-1-i]=g&1;M=Math.max(M,g<3?g:3+4*Math.floor((g-3)/4)+((g-3)&1)+2)}
for(let h=1;h<N;h*=2)for(let i=0;i<N;i++)if(i&h)A[i]^=A[i^h];return [A,M,P.at(-1)]}
function price(c0,c1,j){for(let n=c0.length;n>1;n>>=1){const h=n>>1;
if(j<=h){for(let k=0;k<h;k++){c0[k]+=c0[k+h];c1[k]+=c1[k+h]}}
else {j-=h;for(let k=0;k<h;k++){const a=c0[k],b=c1[k],c=c0[k+h],d=c1[k+h];c0[k]=Math.min(a+c,b+d);c1[k]=Math.min(a+d,b+c)}}}
return j?Math.min(c0[0],c1[0]):c0[0]}
function reading(v,j){let P=1;while(P<j)P*=2;const PS=new Uint32Array(v.length+P);
for(let i=0;i<v.length;i++)PS[i+P]=PS[i]+v[i];
return (L,H)=>{const a=new Uint32Array(P),b=new Uint32Array(P);for(let i=0;i<P&&L+i<H;i++){const start=L+i,c=Math.ceil((H-start)/P),ones=PS[start+c*P]-PS[start];a[start%P]=ones;b[start%P]=c-ones;}
return price(a,b,j)}}
function budget(N,r,C,tMax){let [v,M,p]=encode(N),U=Math.max(M,C),last=0,rec=[];
for(let j=0;j<=tMax;j++){const read=reading(v,j),S=read(r,v.length),T=read(0,v.length);
if(S+1>=U){last=j;rec.push([j,r,S,1+T]);}else break;
if(j===tMax)break;
let lo=r,hi=v.length;while(lo<hi){let mid=(lo+hi)>>1;if(read(r,mid)>=U-1)hi=mid;else lo=mid+1;}r=lo;
const x=new Uint8Array(v.length+1);for(let i=0;i<v.length;i++)x[i+1]=x[i]^v[i];v=x;}
return {N,C,p,last,early:rec.slice(0,9),tail:rec.slice(-2)}}



function compressed(a,b,t){
 const P=a.length,s=P-t;
 if(!s)return a.reduce((z,x,i)=>z+Math.min(x,b[i]),0);
 let R=1;while(R<s)R*=2;
 const f=new Uint8Array(R),pen=new Int32Array(R).fill(1e9),A=new Int32Array(R),B=new Int32Array(R);
 let base=0;
 for(let i=0;i<P;i++){let j=i%R;base+=Math.min(a[i],b[i]);f[j]^=+(a[i]>b[i]);pen[j]=Math.min(pen[j],Math.abs(a[i]-b[i]));}
 for(let j=0;j<R;j++){A[j]=f[j]?pen[j]:0;B[j]=f[j]?0:pen[j];}
 return base+price(A,B,R-s);
}
let seed=32768,count=0;function rand(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>12)%29}
for(let P of [2,4,8,16,32,64,128,256])for(let t=0;t<=P;t++)for(let rep=0;rep<20;rep++){
 let a=Int32Array.from({length:P},rand),b=Int32Array.from({length:P},rand);
 if(compressed(a,b,t)!==price(a.slice(),b.slice(),t))throw Error([P,t,a,b]);count++;
}

if(count!==10360)throw Error(count);
for(let [N,d] of [[65536,17081],[81920,29024]])console.log([N,[32,64,128,256,512,1024].map(C=>{let z=budget(N,d,C,1500);return [C,z.last,z.tail.at(-1)]})]);
```

Additional marked-suffix evaluations (t, common frontier, P, R, unrestricted live minimum, true minimum):
```
31 21887 32 1 21374 21377
63 28172 64 1 18081 18081
95 35467 128 64 14345 14395
111 39387 128 32 12354 12372
119 41372 128 16 11451 11454
123 42387 128 8 10966 10966
125 42855 128 4 10702 10702
126 43103 128 2 10579 10579
127 43356 128 1 10504 10504
159 52608 256 128 5791 5894
191 63432 256 128 813 849
195 64795 256 64 260 271
196 65154 256 64 145 146
```
