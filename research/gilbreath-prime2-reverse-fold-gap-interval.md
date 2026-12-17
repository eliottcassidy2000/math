# A reverse-fold certificate on the actual prime-2 boundary

Let D denote adjacent absolute differences, and let g be the half-gaps between the odd primes, starting at 3: g=(1,1,2,1,2,1,2,3,...). The leading full-prime entry stays 1 exactly while the successive left endpoints of the half-gap array belong to {0,1}. This is the standard normalized formulation (see [Chase–Hunter–Tao, §1.1](https://arxiv.org/html/2607.08712v1)). The following is an incremental sufficient certificate for that target. It is on the actual half-gap array and does not concern periodic auxiliary marks.

After n half-gaps, record the right edge A=(a_0,...,a_(n−1)), in top-to-bottom order. Appending a proposed next half-gap x gives the new right edge
```
y_0=x,    y_(j+1)=|y_j−a_j|.
```
Only its last entry is a new left endpoint. Write F_A(x)=y_n. The accepted append values are exactly F_A^(-1)({0,1}). To find them, pull {0,1} back through the individual folds in reverse order. For a current integer interval [0,R], its pullback through a↦|a−b| is [max(0,b−R),b+R]; in particular it remains anchored at zero if b≤R.

**Reverse stopping rule.** Start with R=1 at the apex of the old half-gap array. Move up its right edge, adding a_j to R only while a_j≤R. An early exit is legal as soon as R reaches max(x,max g_j), where the latter maximum is over the n previous half-gaps. Every cell of the prior array is bounded by that same gap cap, and the remaining upper folds preserve the resulting interval. Reaching x alone is not a sufficient early exit.

More directly and without any independent cap: if all the reverse inequalities a_j≤1+sum_(k>j) a_k hold, then the entire accepted set is exactly [0,1+sum_j a_j]. In general it is a finite union of intervals. Its rightmost endpoint is always 1+sum_j a_j, since the increasing outer branch survives every fold. That endpoint alone is insufficient.

## True-prefix evidence and the skipped prime test

I streamed the first 50,001 appends after 3 using an integer sieve and only the right edge per prefix. Every prefix satisfies every reverse inequality, and the actual next gap lies in the resulting interval. From n=100 onward the smallest margin R−x was 45, at prime 577 (x=5, R=50). Checking all this is finite evidence for a stronger right-edge inequality, not an all-depth proof.

The necessity of the *next* prime, rather than a wheel-passing or even a prime endpoint, appears already at 29. The true prefix has A=(3,1,0,0,0,0,0,1) and accepts [0,6]. Its true next prime, 31, appends 1 and gives right edge (1,2,1,1,1,1,1,1,0). Skipping 31 and appending the prime 37 instead gives (4,1,0,0,0,0,0,0,1). The forged append still passes the current apex, but breaks the reverse budget at its top. Its next acceptance set excludes 0: that is a real loss of anchored interval structure even when both endpoints are prime. The skipped-prime comparison does not prove that every budget breach entails a skipped prime.

## Reproducible finite check

```js
const N=50000, c=700000, s=new Uint8Array(c+1), P=[];
for(let i=2;i<=c&&P.length<N+3;i++) if(!s[i]){
 P.push(i); for(let j=i*i;j<=c;j+=i)s[j]=1;
}
if(P.length!==N+3) throw Error("sieve cap");
const A=new Int32Array(N+2);
let margin=Infinity, witness;
for(let n=0;n<=N;n++){
 let x=(P[n+2]-P[n+1])/2, R=1;
 for(let j=n-1;j>=0;j--){
  if(A[j]>R)throw Error("reverse budget "+n+":"+j);
  R+=A[j];
 }
 if(x>R)throw Error("gap outside interval at "+n);
 if(n>=100&&R-x<margin){margin=R-x;witness=[n,P[n+1],x,R];}
 for(let j=0;j<n;j++){let y=Math.abs(A[j]-x);A[j]=x;x=y;}
 if(x>1)throw Error("actual boundary "+n);
 A[n]=x;
}
if(margin!==45||witness.join()!=="104,577,5,50")throw Error(witness);
```

The remaining uniform target is to turn the consecutive-prime condition into enough control of the additive reverse budget. The method is different from the fixed parity clocks and complementary to the [inverse-theorem obstruction by long shallow blocks](https://arxiv.org/html/2607.08712v1#S5).
