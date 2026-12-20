# A moving binary deadline is an exact one-gap toll ledger

[Hardy's obstruction scan](https://github.com/eliottcassidy2000/math/blob/9cbb62c79db07730016cb2355a399ce0e7064adb/research/hardy-gilbreath-binary-reset-first-prefix-obstructions.md) identifies where the fixed row-128 deadline fails. Here is a deterministic extension rule for the *earliest* moving deadline at an arbitrary one-gap append, together with the full profile through 4,194,304 true prime half-gaps (ending prime 71,378,621).

Let the old prefix become entirely binary for the first time at depth D. Append a single raw half-gap x. At each depth only one new cell appears; its height evolves by h_0=x and h_(t+1)=|h_t−b_t|, where b_t is the old rightmost cell at depth t. From t=D on, every b_t is binary. A zero leaves the new height unchanged, and a one spends one unit until the new height is binary. As the old prefix is unchanged, the new deadline is **D plus the time needed to see max(h_D−1,0) ones on the old right boundary**, provided that many are available; otherwise no nonempty binary row occurs before the old prefix is exhausted. The old binary boundary is known from raw parities alone: for n raw entries its depth-t rightmost bit is the XOR of raw parity at positions n−1−k with k a bit-submask of t. Thus the only new exact integer state needed after depth D is the current appended height, rather than the rest of the previous row.

## Sharp maximum and exact holes

For a deadline d, every admissible appended raw height is at most 1 + B, where B is the sum of the old right boundary b_0,…,b_(d−1). The ceiling 1+B is attained: all those folds are subtractions and end at 1. This bound originates from the single-cone forced-height test in [Euler's note](https://github.com/eliottcassidy2000/math/blob/ed83305d65e1e91d66d8db292df3b3a1cd766d74/research/euler-gilbreath-row110-forced-height-ceilings.md). A cap alone need not be sufficient. The **entire integer interval [0,1+B]** is admissible if and only if every b_t is at most one plus the sum of the later b's. For sufficiency invert the folds backwards from [0,1]: if b≤U then the preimage of [0,U] is [0,b+U]. Conversely, at any violation the height zero at that intermediate input cannot be repaired by the suffix because it becomes b_t > 1 plus the suffix toll budget. Starting at the sum of the earlier b's subtracts down to that zero, furnishing a rejected height in [0,1+B]. This criterion states the interval including zero; the positive interval can be contiguous even if only zero fails.

The earliest binary depth reaches 161 at gap count 1,094,424 and stays there through 4,194,304. There are 60 positive jumps. The three largest jumps all occur at the exact ceiling for their new deadline:
```
new gap count    raw half-gap    depth change   height debt at old depth   old binary toll word
104070             66             96 -> 110      6                         00011010010101
271742             69            112 -> 125      6                         0101011000101
1094420            90            146 -> 159      5                         0000111000011
```
The largest jump is 14 rows; 161 cumulative rows divide into 93 unit tolls and 68 zero waits. Only seven jumps occur at the ceiling; nine jump deadlines have holes even among positive heights below the ceiling. In particular, a raw half-gap of only 2 can delay the deadline by eight rows (at gap count 899). It is the height after the old deadline and the *named* parity rail that determine the delay, not simply the original gap size.

To obtain all prefix deadlines with a single folded tape, at each depth locate the first value above one. If it is at zero-based column j, the maximum binary prefix length is d+j. This is monotone, including the convention where the full tested row is binary. The readout is 112,134,146,161,161 at 2^18,2^19,2^20,2^21,2^22 gaps. The independent one-cone replay checks every jump locally. This is a finite census and an exact extension criterion, not a uniform bound on the debt or on the waits for actual primes.

```js
function movingDeadline(N=4194304,D=260){
 const L=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+1))+100;
 const C=new Uint8Array((L>>1)+1),p=new Uint32Array(N+1);
 let k=0;
 for(let i=3;i<L&&k<=N;i+=2)if(!C[i>>1]){p[k++]=i;if(i*i<L)for(let u=i*i;u<L;u+=2*i)C[u>>1]=1;}
 if(k!==N+1)throw Error("sieve range");
 const initial=Uint16Array.from({length:N},(_,i)=>(p[i+1]-p[i])/2);
 const A=initial.slice(),T=[],steps=[],first=[];let previous=0;
 for(let d=0;d<=D;d++){
   if(A[0]>1)throw Error('leading row');
   let z=0;while(z<N-d&&A[z]<2)z++;
   const n=z+d;
   T.push(n);first.push(A[z]??0);
   if(n>previous){steps.push([previous+1,n,d,p[previous+1],p[n]]);previous=n;}
   if(n===N)break;
   for(let i=0;i<N-d-1;i++)A[i]=Math.abs(A[i]-A[i+1]);
 }
 const jumps=steps.slice(1).map((x,i)=>[x[2]-steps[i][2],...x]).sort((a,b)=>b[0]-a[0]);
 let last=0;
 return {N,last:p[N],d:T.length-1,maxHalfGap:initial.reduce((a,b)=>Math.max(a,b)),samples:[14,15,16,17,18,19,20,21,22].map(i=>{const n=2**i;return [n,T.findIndex(x=>x>=n)];}),steps,jumps:jumps.slice(0,12),T,first};
}
function tolls(Steps){
 const nMax=Steps.at(-1)[0],L=Math.ceil(nMax*(Math.log(nMax)+Math.log(Math.log(nMax))+1))+100;
 const C=new Uint8Array((L>>1)+1),p=[];
 for(let i=3;i<L&&p.length<=nMax;i+=2)if(!C[i>>1]){p.push(i);if(i*i<L)for(let u=i*i;u<L;u+=2*i)C[u>>1]=1;}
 const a=Uint16Array.from({length:nMax},(_,i)=>(p[i+1]-p[i])/2),out=[];
 for(let j=1;j<Steps.length;j++){
   const [n,,d]=Steps[j],D=Steps[j-1][2],v=a.slice(n-1-d,n-1);
   let h=a[n-1],oldh=null,s=[],all=[];
   for(let t=0;t<d;t++){
     const b=v[v.length-1-t];all.push(b);if(t===D)oldh=h;
     if(t>=D){if(b>1)throw Error("old binary");s.push(b);}
     h=Math.abs(h-b);if(t>=D&&h<=1&&t!==d-1)throw Error("early");
     for(let i=0;i<v.length-t-1;i++)v[i]=Math.abs(v[i+1]-v[i]);
   }
   if(h>1||oldh!==1+s.reduce((a,b)=>a+b,0))throw Error("debt");
   const sum=all.reduce((s,b)=>s+b,0);
   const bad=[];for(let x=1;x<=sum+1;x++){let y=x;for(const b of all)y=Math.abs(y-b);if(y>1)bad.push(x);}
   out.push({sum,bad,n,startPrime:p[n-1],endPrime:p[n],raw:a[n-1],D,d,jump:d-D,oldh,rail:s.join(""),one:oldh-1,zero:s.length-oldh+1,intervalLow:p[n-d-1]});
 }
 return out;
}
const R=movingDeadline(),C=tolls(R.steps);
if(R.d!==161||R.steps.length!==61||R.steps.at(-1)[0]!==1094424||R.last!==71378621||
   C.reduce((s,x)=>s+x.one,0)!==93||C.reduce((s,x)=>s+x.zero,0)!==68||
   C.filter(x=>x.bad.length).length!==9||C.filter(x=>x.raw===x.sum+1).length!==7)
throw Error("profile");
```
