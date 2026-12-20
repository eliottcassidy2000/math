# Full-apex Gilbreath fiber with two terminal gaps unobserved

Fix the actual consecutive odd-prime half-gaps through **80,420,113**. Append two synthetic positive integer half-gaps x,y. The full apex in this normalized half-gap triangle is at depth **4,692,520**. Extend the [row-8,192 envelope theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/eb7573e3c0fad50a822e47d6a86c8a1b33f4ef1c/abstract-concepts/gilbreath-row8192-all-penultimate-gaps-and-fano-equality.md) with the [full-apex one-input Pascal replay](https://github.com/eliottcassidy2000/math/blob/244cd4cf245798f332b82dad9e79a56f99f75536/research/littlewood-gilbreath-row129-witness-full-apex-ramp-pascal.md). The new computation reuses the two adjacent Pascal diagonals, not a triangle for each new pair.

Let E be the right diagonal of the fixed ancestry, M its sum, and let h be the right diagonal obtained when only x is appended. Put T(x)=sum h. The possible outputs as y ranges over positive even integers through T(x)+1 are exactly the odd heights
```
1,3,..., max(1, greatest odd integer ≤ x−M).
```
Here M=2,345,738. Thus the **entire parity interval** gives 1 exactly for 1≤x≤2,345,740. In that range the next even y=T(x)+3 gives 3. A common rectangle is all those x and every positive even y through **2,345,766**. The y cap of the rectangle is sharp at x=1. The first failure is x=2,345,741, y=5,502,826,399,012, which gives 3 although T(x)+1 gives 1. Counting the individualized cutoffs up to the sharp x boundary gives **2,151,469,038,811,967,220** synthetic pairs. The [large-gap band law](https://github.com/eliottcassidy2000/math/blob/1cd1759336f8bb965b63643b18b76c968a19ef9a/research/weil-gilbreath-two-gap-bands-at-the-even-apex.md) addresses a different statistic on the far side of this transition: it counts the surviving bands when the whole interval no longer merges.

These are synthetic terminal inputs to a fixed, verified ancestry. No primality of the new endpoints is assumed, and no bound for other ancestries or the infinite Gilbreath wall follows.

## Envelope proof

The first 17 entries of E sum to 34. Test the remaining x≤34 directly after those folds; above 34 the folding map is linear there. The rest of E is binary. As a result h_i=max(x−S_i,(x−S_i) mod 2) from i=17 onward, with S_i the E-prefix sum, and the last center B=max(x−M,(x−M) mod 2). This formula is *not* already valid at i=16; the smaller collar must not be substituted. The parity of T is independent of x because h_i≡x+S_i mod 2 and there are an even number of centers. At x=2 its value is 2,346,777, odd.

Every nonfinal center h_i is at most one plus the sum of the centers to its right. At i≥16 this follows from E_i≤1. For i<16 and x≥66, the first seventeen folds stay nonnegative, h_i≤x, and h_16+h_17=2x−67≥x−1. For x≤65 the inner heights never exceed 65, and from i=512 onward the inner center is either the actual x=2 binary diagonal or its complement. Each of those two suffixes contains more than 66 ones.

Folding a step-two interval by z↦|z−h_i| leaves a step-two interval of parity shifted by h_i. At each nonfinal step the upper endpoint remains exactly one plus the sum of the remaining centers: the old upper endpoint follows the positive branch, and the center inequality prevents the reflected branch from producing a larger value. Just before the final fold the upper endpoint is B+1. Its lower endpoint is q=(B+1) mod 2, attained by taking y=T(x)−B+q on the unreflected branch up to here. The last fold across B therefore gives the odd interval from 1 through max(1,B−q). The next even y=T+3 stays above every folding center and gives 3.

## Exact replay

After an integer collar of 174 folds, the actual row is binary. The two rightmost columns of its future rows are the subset-XOR transforms of its reverse word and of that word without the first entry. These give M and the actual x=2 prefix sums. For an arbitrary x, after S_i≥x−1 the corresponding binary suffix is obtained from the x=2 suffix by parity. Within each x parity and at x≥100, the charge change T(x+2)−T(x) is twice the number of indices whose inner prefix S_i is at most x, including the first seventeen indices which are then on the linear branch. An increasing index pointer computes the count over all x without scanning y or recomputing the cone.

```js
const got=(()=>{
const p0=80420117,D=174,M=p0,S=new Uint8Array((M>>1)+1);S[0]=1;
for(let p=3;p*p<=M;p+=2)if(!S[p>>1])
  for(let n=p*p;n<=M;n+=2*p)S[n>>1]=1;
let g=new Uint8Array(4800000),N=0,last=3;
for(let p=5;p<=M;p+=2)if(!S[p>>1]){
 let h=(p-last)/2;if(h>255)throw Error(h);g[N++]=h;last=p;
}
if(N!==4692520||last!==p0)throw Error("endpoint");

let L=[],E=[],q=N;
for(let d=0;d<D;d++){L.push(g[q-1]);E.push(g[q-2]);for(let i=0;i<q-1;i++)g[i]=Math.abs(g[i]-g[i+1]);q--;}
if(E.slice(16).some(x=>x>1)||L.slice(16).some(x=>x>1)||g.subarray(0,q).some(x=>x>1))throw Error("binary");
const a=g.slice(0,q);a.reverse();
const b=a.slice(1);
function xor(A){for(let k=1;k<A.length;k*=2)for(let j=k;j<A.length;j+=2*k)for(let i=j;i<Math.min(j+k,A.length);i++)A[i]^=A[i-k];}
xor(a);xor(b);
const SE=new Int32Array(N),SU=new Int32Array(N+1);
for(let i=0;i<N;i++){SU[i+1]=SU[i]+(i<D?L[i]:a[i-D]);if(i<N-1)SE[i+1]=SE[i]+(i<D?E[i]:b[i-D]);}

const clamp=(x)=>Math.max(x,x&1);
const rd=(i)=>i<17?null:SE[i];
if(SE[17]!==34||E.slice(17).some(e=>e>1))throw Error("inner seed");
for(let x=0;x<=34;x++)if(E.slice(0,17).reduce((a,b)=>Math.abs(a-b),x)!==((x-34)&1))throw Error("inner ramp");
const R=N-64,M0=SE[N-1],K=M0+2;
if(SE[512]<99||Math.min(SU[N]-SU[512],N-512-(SU[N]-SU[512]))<66||E.slice(0,17).some(e=>e>6))throw Error('early envelope');
function charge(x){let j=17;while(j<N&&SE[j]<x-1)j++;
 let p=x,H=0;for(let i=0;i<17;i++){H+=p;p=Math.abs(p-E[i]);}
 for(let i=17;i<j;i++)H+=clamp(x-SE[i]);
 const suffix=SU[N]-SU[j];return H+(x&1?N-j-suffix:suffix);
}
const small=Array.from({length:102},(_,i)=>charge(i+1));
const off=Math.min(...small);
if((N&1)!==0||small.some(h=>!(h&1)))throw Error("parity");
let P=[small[99],small[100]], j=17;
let total=small.slice(0,99).reduce((a,h)=>a+BigInt((h+1)/2),0n);
for(let x=100;x<=K;x++){
 const i=x&1,H=P[i];total+=BigInt((H+1)/2);
 while(j<N&&SE[j]<=x)j++;
 P[i]+=2*j;
}
const badT=charge(K+1), badY=badT-3; if(K+1-(SE[N-1])!==3||!(badT&1)||badY%2)throw Error('witness');return {N,M0,K,off,threshold:off+1,minArg:small.indexOf(off)+1,total:String(total),last:charge(K),x2:charge(2),badT,badY};

})();
if(JSON.stringify(got)!=="{\"N\":4692520,\"M0\":2345738,\"K\":2345740,\"off\":2345765,\"threshold\":2345766,\"minArg\":1,\"total\":\"2151469038811967220\",\"last\":5502821706495,\"x2\":2346777,\"badT\":5502826399015,\"badY\":5502826399012}")throw Error(JSON.stringify(got));
console.log(got);
```
