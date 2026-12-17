# One omitted prime: a two-ceiling calibration through 30,000 prefixes

The [general prime-subsequence witness](gilbreath-reset-induction-ordered-prime-subsequence-barrier.md) skips three primes. The [single-skip calibration](gilbreath-terminal-reset-sharp-excess-monoid-and-single-skip.md) already breaks suffix completeness at 29→37. At that location the actual successor of 37, namely 41, is two units *inside* the restored top unit-height interval [39,51]. The rightmost hole is 37 itself, not a permissible future endpoint.

Here is a finite census of the more constrained experiment. For each authentic prefix ending at p_i, omit only p_(i+1), append q=p_(i+2), then append its authentic successor s=p_(i+3). Require q to lie below the preceding total ceiling and its new wall to be 1; also require s below the new total ceiling. These are the same geometric ceiling locks as in the longer witness. Index primes from p_0=2.

**Exhaustive result for 1≤i≤30,000.** Exactly 29,996 indices pass both ceilings and the first unit-height lock. None of them lands at height greater than 1 after s. Exactly one breaks the suffix test after q: (p_i,p_(i+1),q,s)=(29,31,37,41). Its top unit-height interval begins at 39. Thus the one-skip certificate failure is much easier than a one-skip wall failure under both ceilings, at least on this initial range. This is a finite scan, not a theorem for all prefixes or a certificate for the original wall.

```js
const N=1400000,C=new Uint8Array(N),P=[];
for(let p=2;p<N;p++)if(!C[p]){
 P.push(p);if(p*p<N)for(let j=p*p;j<N;j+=p)C[j]=1;
}
const L=30000,R=new Int32Array(L+2),A=new Int32Array(L+2);
R[0]=2;let m=0;const hits=[];
for(let i=1;i<=L;i++){
 let x=P[i],p;
 for(let j=0;j<=i;j++){p=R[j];R[j]=x;x=Math.abs(x-p);}
 const q=P[i+2],s=P[i+3];let a=q,sum=1,cap=1;
 for(let j=0;j<=i;j++){cap+=R[j];A[j]=a;sum+=a;a=Math.abs(a-R[j]);}
 if(a!==1||q>cap||s>sum+a)continue;
 A[i+1]=a;m++;
 let v=s;for(let j=0;j<=i+1;j++)v=Math.abs(v-A[j]);
 if(v!==1)throw Error([i,q,s,v]);
 let U=2;
 for(let j=i;j>0;j--){
  if(A[j]>U){const lo=sum+a-2*U;hits.push([i,P[i],P[i+1],q,s,lo,s-lo]);break;}
  U+=A[j];
 }
}
if(m!==29996||JSON.stringify(hits)!=="[[9,29,31,37,41,39,2]]")throw Error([m,hits]);
```
