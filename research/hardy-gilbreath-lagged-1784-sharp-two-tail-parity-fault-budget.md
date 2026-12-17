# Sharp parity-read fault budget for the two tails at the 1,784th rooted append

For the first 100,000 primes and the bounded-append gap cap 114, retain the trusted earlier stages and the two fixed cutoffs of the [lagged height certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/da80947df07d5ffb3159b3c52a4455295a6b7bb9/research/gilbreath-rooted-previous-edge-height-staircase.md). The last step can be certified despite any e erased observations and b wrong bits with **2b+e≤22**. In particular it tolerates **22 erasures or 11 wrong readings**, improving the [15-window bound of 14 erasures or 7 wrong readings](https://github.com/eliottcassidy2000/abstract-structures/blob/8994debef90d0f957192ebbfc69d1232eda4f4d4/research/gilbreath-lagged-height-parity-fault-budget.md). The guarantee is sharp for certifying these two tail-weight inequalities from parity observations alone in the binary Pascal model. It is not sharpness for the actual integer continuation problem.

## Short complementary stencil

The observation word A has length 99,902 and satisfies D^1783 B=A, with D=1+shift over F₂ and B the latest parity edge on the corresponding coordinates. The required suffix weights in B are at least 56 from index 98,067 and at least one from index 99,850. No corrupted bit is used to recompute heights or cutoffs.

Set Q=2048 and use D^(Q−1783)=D^265 on the old observations. The resulting checks are B_i+B_(i+2048). Their stencil on A is {0,1,8,9,256,257,264,265}. From the 56-weight cutoff there are 1,570 checks, with **786** ones on the genuine A. The 1,570 pairs of B cells are disjoint because the initial indices span fewer than 2,048 consecutive indices. Thus each nonzero check forces a separate unit of weight after the cutoff.

Discard checks touching erased observations. Each erased or wrong bit touches at most eight checks. The number of observed ones on surviving checks minus 8b is a sound lower bound on the required weight. On the genuine data with these faults it is at least 786−8(2b+e), already at least 610 at fault budget 22, so the 56-weight requirement has plenty of slack. The deepest suffix of A has **23** ones, because A_i=1 forces nonzero B at or after i. Counting the visible ones there and subtracting b gives at least 23−(2b+e), which is positive exactly through budget 22.

## Why no parity-only certificate of the two inequalities can pass the next threshold

Change the genuine A by replacing only A[99850:] by zeros, toggling exactly 23 observations. There is a binary B' with an all-zero suffix B'[99850:] realizing this modified A: work backward through D^1783 B'=A', using the unit coefficient of the leftmost B' coordinate to solve each equation before 99,850. Hence the two observation words, one certifying the requested weights and one permitting zero at the deepest tail, have distance 23. Their admissible corrupted reports intersect as soon as 2b+e≥23 (erase chosen differing slots, then split remaining differences between the two reports). So no parity-only decoder that must certify both lagged inequalities can improve the uniform bound in this model. This indistinguishability argument does not assert that B' is reached by any genuine bounded integer strip.

The mechanism complements disjoint old-window packing: here old observations may be reused, but the limited number of checks an old bit can contaminate is accounted for, and the *new* pairs, whose mass is added, are physically disjoint.

## Replay

```js
function primeEdge(N){
 const flag=new Uint8Array(1500000),p=[];
 for(let i=2;i<flag.length&&p.length<N;i++)if(!flag[i]){
  p.push(i);if(i*i<flag.length)for(let j=i*i;j<flag.length;j+=i)flag[j]=1;
 }
 const a=Int32Array.from(p.slice(2),(x,i)=>(x-p[i+1])/2),K=Math.max(...a),l=a.length;
 let n=l,pre=[],d=0;
 for(;;){
  if(a[0]>1)throw Error('existing left edge');
  let m=0;for(let j=0;j<n;j++)m=Math.max(m,a[j]);
  if(m<=1)break;
  pre.push(a[n-1]);for(let j=0;j<n-1;j++)a[j]=Math.abs(a[j]-a[j+1]);n--;d++;
 }
 const bin=Uint8Array.from({length:n},(_,i)=>a[n-1-i]);
 for(let b=1;b<n;b*=2)for(let i=0;i<n;i++)if(i&b)bin[i]^=bin[i-b];
 return {N,end:p.at(-1),K,bin,depth:d,pre};
}
function faultDistance(){
 const {bin:A}=primeEdge(100000),j=1783,Q=2048,d=Q-j,lo=98067,tail=99850;
 const sm=Array.from({length:d+1},(_,i)=>i).filter(i=>(i&d)===i);
 const C=[];
 for(let i=lo;i+d<A.length;i++)C.push(sm.reduce((z,s)=>z^A[i+s],0));
 return {N:A.length,stencil:sm,checks:C.length,ones:C.reduce((a,b)=>a+b,0),deep:A.slice(tail).reduce((a,b)=>a+b,0)};
}
const got=faultDistance();
if (got.N!==99902||got.ones!==786||got.deep!==23||got.checks!==1570||
    got.stencil.join()!=="0,1,8,9,256,257,264,265")throw Error(JSON.stringify(got));
```
