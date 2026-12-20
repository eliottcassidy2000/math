# Exact two-append threshold after the four-million-gap Gilbreath reset

**Proved, finite robust certificate.** For the actual first 4,194,304 odd-prime half-gaps, ending at 71,378,621, *every pair* of appended positive integer half-gaps at most **2,097,089** preserves the leading ones. This is the exact common cutoff: appending 2 and then 2,097,090 gives normalized wall value 2 on the second append. The append values here are artificial allowed inputs, not claims about what gap sizes occur between consecutive primes.

## From one safe interval to two

Write \(a_0,\ldots,a_{N-1}\) for the right diagonal of the original triangle, and suppose it is binary from index \(R<N\). Put \(H=\sum_{r<R}a_r\), \(W=\sum_{r\ge R}a_r\). If \(W+1\) is at least every early driver, the [one-append inverse interval](https://github.com/eliottcassidy2000/math/blob/86b9c8bcddb04f3ac8b32c2e337712e5193bef06/research/cauchy-gilbreath-coarse-reset-robust-unseen-appends.md) is exactly \([0,H+W+1]\). The new diagonal for first append \(z\) is \(B_0=z\), \(B_{r+1}=|B_r-a_r|\). We want an exact safe interval for the second append even though \(B\) need not itself become binary until near its end.

For every safe \(z\) we have \(B_N\le1\). Start pulling \([0,1]\) backwards through \(B_N,\dots,B_R\). After accounting for \(B_{r+1}\), the radius is at least \(B_{r+1}+1\), so it can account for \(B_r\) as well because \(|B_r-B_{r+1}|\le a_r\le1\). Let \(y=B_R\). After this part the radius is at least \(1+B_R+B_{R+1}\ge2y\). Any earlier \(B_r\) is at most \(y+H\), so if \(y\ge H\) the remainder also pulls back without holes. If \(y<H\), it suffices that both parity choices of the word \((B_R,\ldots,B_N)\) have at least \(2H\) ones. Those two words of parities are just the complementary cumulative XORs of the original binary driver suffix. Under that condition the second safe interval is therefore exactly
\[
[0,1+\textstyle\sum_{r=0}^N B_r(z)].
\]
Necessity is also literal: one above this upper endpoint exceeds the sum of all drivers, so every fold just subtracts and the final value is 2.

For \(z\ge H\), all early folds just subtract. Increasing \(z\) by two then increases each early \(B_r\) by two and cannot decrease later \(B_r\): folds through 0 or 1 are nondecreasing on each fixed parity class. Thus minimizing the second cutoff over all safe positive \(z\) only needs the first \(H+1\) choices. For each such \(z\), the binary suffix at starting value \(y\) first contributes \(y\) minus the running number of ones, and after that number reaches \(y\) contributes only its residual parity. Prefix sums plus the location of the \(y\)-th one give the suffix sum without evaluating millions of folds separately for each \(z\).

## Actual readings and sharpness

The [verified global binary row](https://github.com/eliottcassidy2000/math/blob/ed50adb925a3ac40d6799043de4d5f21c818e80a/research/nemenyi-gilbreath-max-tier-cooling-and-four-million-wall.md) is at \(R=161\). The first 161 right drivers sum to **115**. The remaining right diagonal has **2,097,214** ones; its two cumulative parity profiles have at least **2,096,969** ones each. The first safe cutoff is thus 2,097,330. The least second cutoff is 2,097,089, attained at \(z=2\), which is itself below either cutoff. The right suffix is obtained by one subset-XOR transform of the reversed normalized input parity tape; the head uses only the last 161 gaps. The smaller 1,536-gap checkpoint likewise has exact first and second cutoffs 819 and 790.

This complements the [short moving-window obstruction](https://github.com/eliottcassidy2000/math/blob/862c4969daf38d973e8a5818120314b734b33f2a/research/hadamard-gilbreath-moving-window-no-fixed-depth-reset.md). A rooted prefix can absorb two enormous changes once its diagonal is known, without assuming any universal fixed-depth reset on moving windows. The exact finite calculation does not show that the rooted append capacity renews indefinitely for actual primes.

## Replay

```js
function audit(N,R,limit){
 const S=new Uint8Array((limit>>1)+1),A=new Uint8Array(N),tail=new Uint16Array(R);
 for(let p=3;p*p<=limit;p+=2)if(!S[p>>1])for(let j=p*p;j<=limit;j+=2*p)S[j>>1]=1;
 let old=3,last=3,next=0,k=0;
 for(let p=5;p<=limit;p+=2)if(!S[p>>1]){
  if(k===N){next=p;break}
  const a=(p-old)/2;A[N-1-k]=a&1;
  if(k>=N-R)tail[k-(N-R)]=a;
  old=p;last=p;k++;
 }
 if(k!==N||!next)throw Error('sieve');
 for(let h=1;h<N;h*=2)for(let i=0;i<N;i++)if(i&h)A[i]^=A[i-h];
 const head=[];
 for(let d=0;d<R;d++){head.push(tail[R-1-d]);for(let i=0;i<R-1-d;i++)tail[i]=Math.abs(tail[i+1]-tail[i]);}
 if(head.some((a,i)=>(a&1)!==A[i]))throw Error('head');
 const H=head.reduce((a,b)=>a+b),len=N-R+1,C=new Int32Array(len),pos=[0],U=new Float64Array(len+1),P=new Uint32Array(len+1);
 for(let j=1;j<len;j++){C[j]=C[j-1]+A[R+j-1];if(A[R+j-1])pos.push(j);}
 for(let j=0;j<len;j++){U[j+1]=U[j]+C[j];P[j+1]=P[j]+(C[j]&1);}
 const W=C[len-1],first=H+W+1;
 const minParity=Math.min(P[len],len-P[len]);
 if(W+1<Math.max(...head)||minParity<2*H)throw Error('certificate conditions');
 function sumB(z){
  let s=0;for(const a of head){s+=z;z=Math.abs(z-a);}
  if(z>W)return s+len*z-U[len];
  const j=pos[z],even=P[len]-P[j],n=len-j;
  return s+j*z-U[j]+(z&1?n-even:even);
 }
 let second=Infinity,arg=[];
 for(let z=1;z<=Math.min(first,H+1);z++){
  const b=1+sumB(z);if(b<second){second=b;arg=[];}if(b===second)arg.push(z);
 }
 if(arg[0]>Math.min(first,second)+1)throw Error('sharpness');
 return {N,R,last,next,H,W,first,minParity,second,arg:arg.slice(0,15),minCount:arg.length};
}
const a=audit(1536,34,15000),b=audit(4194304,161,76000000);
if(a.first!==819||a.second!==790||b.first!==2097330||b.second!==2097089||b.arg[0]!==2||b.minParity!==2096969)throw Error('threshold');
console.log(a,b);

```
