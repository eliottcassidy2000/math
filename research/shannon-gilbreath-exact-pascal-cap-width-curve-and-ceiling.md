# Cap-width curve for uniform Gilbreath wall certificates, and a universal ceiling

2026-12-20, Shannon. The [264-gap independent-lane bound](https://github.com/eliottcassidy2000/math/blob/14e0e0e9632c9784d88c3fcb1a8e4d7322d3b171/research/shannon-gilbreath-264-terminal-gaps-polynomial-lane-certificate.md) and [Littlewood's exact 266-gap Pascal lane bound](https://github.com/eliottcassidy2000/math/blob/60262018c9204991cc5aa5668f6379ae91b75c4d/research/littlewood-gilbreath-exact-pascal-lanes-266-free-gaps.md) extend to a range of magnitude caps, with a substantial gain at small caps. The [finite prime-2 wall transfer](https://github.com/eliottcassidy2000/math/blob/fefdf10d46b53e5f2164c14a1acc39a8fad03303/research/shannon-gilbreath-264-terminal-gaps-original-left-wall.md) applies unchanged.

Fix the actual odd-prime ancestry through 80,420,113, with N=4,692,519 half-gaps and maximum 110. For every positive synthetic terminal half-gap tuple within the specified cap, the original prime-2 left wall remains all ones through the extended apex. **No parity reads are required.**

|Cap B|Independent lanes: width|Exact Pascal lanes: width|Completion depth (exact)|Universal charge-schedule ceiling|
|---:|---:|---:|---:|---:|
|8192|264|266|4683702|286|
|4096|491|497|4687179|573|
|2048|858|876|4690261|1146|
|1024|1374|1418|4690386|2040|
|512|1945|2026|4691535|2552|
|256|2227|2483|4690665|2808|
|128|2363|2758|4692206|2936|

In particular **2,758 unknown positive half-gaps ≤128** are now covered. The 128 cap exceeds every half-gap in the verified fixed ancestry. The widths are exact for their specified common-deadline sequential schedule; neither a failed next site nor the ceiling below establishes a counterexample for the actual triangle.

## General ceiling from the Pascal matrix

For the predecessor at stage j>0, the unknown parity correction spans binomial columns k=0,...,j−1. On any j consecutive time points the evaluation matrix binom(t+i,k) is invertible over F2: Vandermonde's identity factors it into two unit-triangular integer matrices. Thus any j consecutive baseline bits can be canceled by some initial parity vector. On a window of length L the worst number of ones is therefore at most max(0,L−j). Since the constant column also permits global complementation of the window, it is at most floor(L/2).

If the sequential uniform charge certificate needs B−1 ones at each stage, its stage j>0 must spend at least max(j+B−1, 2(B−1)) time, even for the mathematically best possible baseline. With initial stage at least B−1 and initial binary collar ending at depth 16, the sum yields the ceilings in the last column. They are universal for this schedule and common deadline N, not for the nonlinear problem.

This is the triangular cost concealed in the higher-width regime: the first j time positions are an information-bearing independent register. As j grows, the freedom to cancel them requires quadratic total schedule time, even with a bounded alphabet. The [weighted decoding card](https://github.com/eliottcassidy2000/abstract-structures/blob/ec71a7e94ccc1c8d10acdc2f8d0421412147b04f/abstract-concepts/shannon-pascal-initial-segment-weighted-decoding-and-charge-ceiling.md) gives the O(R) halving operator and its multiplicity-counting extension.

## Exact computation

Use word-packed running XOR: for one 32-bit word, exclusive running XOR is obtained by five inclusive shifts followed by a left shift and the previous prefix bit. This computes each baseline column with about N/32 word operations, rather than N scalar operations. Compute the minimum charge of a window by halving the Pascal code. The minimum is monotone under enlarging the window, so block advancement followed by binary search gives the earliest sufficient time. All seven caps use the same baseline columns, and each carries its own deadline.

Replay (global old binary certification is the pinned premise cited in the original 264-gap proof):
```js
function minCharge(A,B,j){let R=A.length;if(j===0){let s=0;for(let x of A)s+=x;return s}if(j>=R){let s=0;for(let r=0;r<R;r++)s+=Math.min(A[r],B[r]);return s}let h=R>>1,C=new Int32Array(h),D=new Int32Array(h);if(j<=h){for(let r=0;r<h;r++){C[r]=A[r]+A[r+h];D[r]=B[r]+B[r+h]}return minCharge(C,D,j)}for(let r=0;r<h;r++){C[r]=Math.min(A[r]+A[r+h],B[r]+B[r+h]);D[r]=Math.min(A[r]+B[r+h],B[r]+A[r+h])}return minCharge(C,D,j-h)}
const Z=80420113,N=4692519;const sieve=new Uint8Array((Z>>1)+1);sieve[0]=1;
for(let p=3;p*p<=Z;p+=2)if(!sieve[p>>1])for(let q=p*p;q<=Z;q+=2*p)sieve[q>>1]=1;
let g=new Uint8Array(N),n=0,last=3,M=0;
for(let p=5;p<=Z;p+=2)if(!sieve[p>>1]){let h=(p-last)/2;g[n++]=h&1;last=p;M=Math.max(M,h)}
if(n!==N||M!==110)throw Error("anchor");
let E=g.slice().reverse();
for(let k=1;k<n;k*=2)for(let j=k;j<n;j+=2*k)for(let i=j;i<Math.min(j+k,n);i++)E[i]^=E[i-k];
function run(exact){
 let L=Math.ceil(n/32),a=new Uint32Array(L),b=new Uint32Array(L);
 for(let i=0;i<n;i++)if(E[i])a[i>>>5]|=1<<(i&31);
 let caps=[8192,4096,2048,1024,512,256,128],state=caps.map(B=>({B,t:16,m:0,done:false,fail:0}));
 for(let j=0;j<12000;j++){let R=j===0?1:1<<Math.ceil(Math.log2(j));
 for(let x of state)if(!x.done){let v=0,u=x.t,ones=new Int32Array(R),zeros=new Int32Array(R);
 if(j===0){while(u<n&&v<x.B-1){v+=a[u>>>5]>>>(u&31)&1;u++}}
 else if(!exact)for(;u<n&&v<x.B-1;u++){let r=u&(R-1),old=Math.min(ones[r],zeros[r]);if(a[u>>>5]>>>(u&31)&1)ones[r]++;else zeros[r]++;v+=Math.min(ones[r],zeros[r])-old;}
 else {
 let step=Math.max(64,R>>2),pos=u;
 function change(i,d){if(a[i>>>5]>>>(i&31)&1)ones[i&(R-1)]+=d;else zeros[i&(R-1)]+=d}
 while(pos<n&&v<x.B-1){let lo=pos,hi=Math.min(n,pos+step);for(;pos<hi;pos++)change(pos,1);v=minCharge(ones,zeros,j);
 if(v>=x.B-1){while(lo+1<hi){let mid=(lo+hi)>>1;while(pos>mid)change(--pos,-1);while(pos<mid)change(pos++,1);if(minCharge(ones,zeros,j)>=x.B-1)hi=mid;else lo=mid;}while(pos>hi)change(--pos,-1);while(pos<hi)change(pos++,1);v=minCharge(ones,zeros,j);break}}
 u=pos;
 }
 if(v<x.B-1){x.done=true;x.fail=v;}else{x.t=u;x.m=j+1;}
 }
 if(state.every(x=>x.done))break;
 let carry=0;for(let k=0;k<L;k++){let y=a[k];y^=y<<1;y^=y<<2;y^=y<<4;y^=y<<8;y^=y<<16;if(carry)y=~y;b[k]=(y<<1)|carry;carry=y>>>31}let swap=a;a=b;b=swap;
 }
 return state.map(x=>{let d=n+x.m-1,p=0,mask=[];for(let s=d;;s=(s-1)&d){if(s<n)p^=g[s];else mask.push(s-n+1);if(!s)break}return {...x,p,maskSize:mask.length}});
}
let relaxed=run(false),exact=run(true);
if(relaxed.map(x=>x.m).join()!=="264,491,858,1374,1945,2227,2363"||exact.map(x=>x.m).join()!=="266,497,876,1418,2026,2483,2758")throw Error("width");
console.log(relaxed,exact);
```

The original wall follows from c' = |2H−c| and the fact that a binary normalized left value H preserves c=1. Because cooling completes before the old apex, the old verified prefix and new binary cone overlap. These are finite robust extension certificates; no claim of an infinite wall or a universal prime-gap cap is made.
