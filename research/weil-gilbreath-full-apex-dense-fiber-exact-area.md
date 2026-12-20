# Count the entire merged side of the two-gap apex

Use the [sharp full-apex parity envelope](https://github.com/eliottcassidy2000/math/blob/c5cd0587f64907d9b6da8b3ed11b4d317fa968f9/research/lagrange-gilbreath-full-apex-two-gap-sharp-parity-envelope.md), which identifies the exact range of penultimate half-gaps where the whole final parity interval merges. The [far-side bands](https://github.com/eliottcassidy2000/math/blob/1cd1759336f8bb965b63643b18b76c968a19ef9a/research/weil-gilbreath-two-gap-bands-at-the-even-apex.md) instead count successful last half-gaps after the whole interval ceases to merge.

Freeze the actual ancestry through 80,420,113 and let u,v be the last two synthetic positive half-gaps. Write C_i(u) for the inner right diagonal obtained by appending u, S_i for the old diagonal prefix sums, and T(u)=Σ_i C_i(u) over the full apex's fold centers. Let U=2,345,740. For each 1≤u≤U the full fiber of output 1 over positive *even* v is exactly [2,T(u)+1] in step two. The upper cutoff is sharp because for v>T(u)+1 every fold remains on the positive branch. At the even aperture the output has fixed odd parity on even v, and even parity on odd v, because T(u) is always odd.

## Count without listing rows of pairs

The number of points below all the merged cutoffs is Σ_{u=1}^U (T(u)+1)/2. Reverse the sums: for every i the sum Σ_{u=1}^U C_i(u) contributes once. After the initial 17-fold collar we have C_i(u)=max(u−S_i,(u−S_i) mod 2). A direct check at i=17 proves the base case up through S_16, after which the large inputs are on the positive branch. The old diagonal is binary from row 15 onward; a unit fold advances the ramp parameter by one. Since U≥S_i throughout, the sum of this clipped ramp over u is exactly
```
floor(S_i/2) + (U−S_i)(U−S_i+1)/2.
```
The collar uses direct values at u≤S_i and the same triangular tail past S_i. Thus, in the final three cutoff heights U∈{S,S+1,S+2}, the total is given by one quadratic in U, and a single linear scan of the old diagonal suffices. There is no array of billions of candidate intervals.

To find the largest common rectangle with first half-gap interval 1,…,U, it suffices to check u≤35: at u≥34 all early folds lie on the positive branch and the later clipped ramps are nondecreasing separately on odd and even u. The first point above the merger threshold can be certified from the maximal-output proof: write B=C_last(U+1)=3. Taking v=T(U+1)−B reaches zero just before the final fold along the no-reflection branch, so gives 3; taking v=T(U+1)+1 gives 1.

## Exact counts

- **Even apex (row 4,692,520), output 1:** **2,151,469,038,811,967,220** positive terminal pairs in the dense regime u≤2,345,740.
- **Previous odd row, output 1:** **2,151,469,038,811,967,219** such pairs in the same u-range, now with the appropriate final parity for each u. This differs by exactly one, despite the roughly two quintillion successful pairs.
- **Even apex, output 0:** **2,151,466,287,401,113,972** pairs in the complete merging regime u≤2,345,739, with positive odd final half-gaps.
- The largest common even final-gap cutoff across the whole output-one merger range is 2,345,766 and occurs only at u=1. This common rectangle has 2,751,278,568,420 pairs, vastly fewer than the varying-cutoff fibers.
- At u=2,345,741, final gap 5,502,826,399,012 gives 3, whereas 5,502,826,399,016 gives 1.

For the odd-row comparison use the [full dense-to-sparse transition at both apex depths](https://github.com/eliottcassidy2000/math/blob/c523c2152d7fa5cae62dde47be0e1a0ac5acbd70/research/gilbreath-full-apex-sharp-dense-to-sparse-two-gap-transition.md). Removing the final center C_last from the sum T changes the number of positive admissible marks by floor(C_last/2), allowing the parity of the earlier output-one fiber to vary with u. On 1≤u≤S+2 the clipped ramp gives C_last∈{0,1} except for C_last(S+2)=2. Hence only one mark is lost in the total. For output zero use the [odd-final-gap cutoff](https://github.com/eliottcassidy2000/math/blob/88f47a3cfb9e9809be760ca99427039eebc3853c/research/littlewood-gilbreath-full-apex-two-gap-exact-envelope.md#the-companion-zero-cutoff-and-all-late-depths): for u≤S+1 there are (T(u)+1)/2 positive odd values from 1 through T(u), so the count is the even-apex output-one count minus its last u-column.

As in the [Young-diagram staircase transfer](https://github.com/eliottcassidy2000/math/blob/83ad66be0d84e132a8e54696b25556fa5bc820a5/05-knowledge/results/staircase_source_sink_s164.out), the two marked boundaries matter: looking only at the common rectangle loses the area under the true staircase. These counts concern a fixed earlier ancestry and synthetic terminal pairs, not a distribution or a bound on consecutive prime gaps.

## Replay

```js
const result=(()=>{
const X=80420113,S=new Uint8Array((X>>1)+1);S[0]=1;
for(let p=3;p*p<=X;p+=2)if(!S[p>>1])for(let x=p*p;x<=X;x+=2*p)S[x>>1]=1;
const A=new Uint8Array(4800000),B=[];let p0=3,N=0;
for(let p=5;p<=X;p+=2)if(!S[p>>1]){const h=(p-p0)/2;if(h>255)throw Error("gap overflow");A[N++]=h;p0=p;}
if(N!==4692519||p0!==X)throw Error("anchor");
let n=N;for(let r=0;r<174;r++){B.push(A[n-1]);for(let i=0;i<n-1;i++){const d=A[i+1]-A[i];A[i]=d<0?-d:d;}n--;}
const old=A.subarray(0,n);if(old.some(x=>x>1))throw Error("not binary");
old.reverse();
for(let h=1;h<n;h*=2)for(let i=0;i<n;i+=2*h)for(let j=i+h;j<Math.min(i+2*h,n);j++)old[j]^=old[j-h];
const depth=N+1,end=N,get=i=>i<174?B[i]:old[i-174];
let Sfinal=0;for(let i=0;i<end;i++)Sfinal+=get(i);const U=Sfinal+2;
if(B.slice(15).some(x=>x>1))throw Error("binary collar");
const D=17,prefix=B.slice(0,D),K=prefix.reduce((a,b)=>a+b,0);
if(K!==34)throw Error("charge");
const fold=(u,J)=>J.reduce((x,z)=>Math.abs(x-z),u);
for(let u=0;u<=K;u++)if(fold(u,prefix)!==((u-K)&1))throw Error("initial ramp");
let s=0,rem=0,big=0n,par=0;
const short=Array(36).fill(0),samples={};
const marks=[1,2,3,U,U+1];
for(let i=0;i<depth;i++){
 if(i<D){const P=B.slice(0,i);let v=0;for(let u=1;u<=s;u++)v+=fold(u,P);rem+=v+(U-s)*(U-s+1)/2;for(let u=1;u<=35;u++)short[u]+=fold(u,P);}
 else{rem+=Math.floor(s/2)+(U-s)*(U-s+1)/2;for(let u=1;u<=35;u++)short[u]+=Math.max(u-s,(u-s)&1);}
 if((i&255)===255){big+=BigInt(rem);rem=0;}par^=s&1;
 for(const u of marks){const z=i<D?fold(u,B.slice(0,i)):Math.max(u-s,(u-s)&1);samples[u]=(samples[u]??0)+z;}
 if(i<end)s+=get(i);
}
big+=BigInt(rem);
if(par!==1||s!==Sfinal)throw Error("parity");
const best=Math.min(...short.slice(1,36)),where=short.slice(1,36).map((x,i)=>x===best?i+1:null).filter(i=>i!==null);
return {N,depth,U,s,big:String((big+BigInt(U))/2n),bestEven:best+1,where,samples,rectangle:String(BigInt(U)*BigInt((best+1)/2)),sharpFailureFinalGap:samples[U+1]-3};
})();
if(result.big!=="2151469038811967220" || result.bestEven!==2345766 ||
 result.rectangle!=="2751278568420" || result.sharpFailureFinalGap!==5502826399012)
 throw Error(JSON.stringify(result));
if(BigInt(result.big)-(BigInt(result.samples[result.U])+1n)/2n!==2151466287401113972n)
 throw Error("zero count");
```
