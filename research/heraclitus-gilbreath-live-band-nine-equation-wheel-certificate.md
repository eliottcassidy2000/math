# Nine parity equations already certify the first positive live-band toll

At the prime prefix ending 99,991, use cap 16 for 108 hypothetical appended half-gaps and the failed 57-site Pascal band [9533,9590). [The zero witness through 131](https://github.com/eliottcassidy2000/math/blob/823ba0ae858c14c1085fc0e88b064401f7d65ffc/research/gilbreath-live-pascal-band-wheel-131-zero-toll.md), [Euler's live-wheel boundary](https://github.com/eliottcassidy2000/math/blob/1897683d93a7f1c307d7615926f8ddab97a5341b/research/euler-gilbreath-wheel137-197-live-band-boundary.md), and [Kaczynski's full synchronous-band analysis](https://github.com/eliottcassidy2000/math/blob/88f3323e826318b1b4f802a9d74e25434fe0e853/research/gilbreath-live-band-first-wheel-threshold-synchronous-pascal.md) distinguish ruling out an individual history from ruling out the entire zero family. This note gives a short **projection certificate**, not another full-band minimization.

Order the 57 equations by band index and row-reduce using the latest chronological append bit as the pivot, eliminating previously inserted pivots only when needed. Number appended bits 1 to 108. The pivot bits are 52–108. Keep only the first 11 equations in pivot order. Already at wheel 137 their constraints cannot all be obeyed by the first 62 steps of any path that can be extended to 108 cap-16 steps. More precisely:

* For wheel 137, among those 11 pivot equations the smallest certificate uses **nine**. Exactly two subsets of size nine work:
  * 52,54,55,56,58,59,60,61,62;
  * 52,54,56,57,58,59,60,61,62.
* At wheel 197, only **five** suffice: any of the consecutive pivot blocks 56–60, 57–61, 58–62. No subset of four of those first 11 equations suffices for this projected test. This still leaves cap feasibility: the 197 wheel has long cap-16 paths, just not zero band.

These are subsets of the **named echelon equations**, not claims about the smallest arbitrary set of readouts. At wheel 137 the feasible set of 11-coordinate discrepancy signatures has size 1,923; at 197 it has size 1,338. Neither contains zero.

## Why the small test is exact as a projection

At step t and for each 11-bit signature, store a bitset of possible half-positions. An even increment (2,4,…,16) preserves the signature. An odd increment (1,3,…,15) XORs the t-th column of the projected parity matrix into it. Both shifts are intersected with the wheel eligibility mask. They are also intersected with the positions from which at least 108−t more steps fit in the wheel DAG. That completion check is exact **without additional parity constraints**: the DAG is acyclic, and an initial segment of a long path is a path of any shorter required length. All locations of a cap-16, 108-step lift lie in the finite interval [0,1728]; if the increasing list of eligible sites already has a gap >16, the component starting at 0 ends there. At step 62 the equations in this projection are fully determined but the remaining bits are otherwise free. Thus a failed projection really rejects every possible zero-toll history. A surviving signature may still fail untested band rows.

Track each transformed equation's mask of original band rows. Projecting the 57 unit error vectors in those rows gives a generating set of 11-bit signatures. A breadth-first distance from zero in that XOR graph gives the least number of original ones compatible with a projected discrepancy. It is exact for the projected fiber: in a shortest XOR expression no generator needs repeating, and each distinct nonzero generator can be realized by an original coordinate. This independently yields a one-unit lower bound for the live band at both wheels, but **not** the larger exact full-band debts from the synchronous computation.

One broader use is to search for short proofs of positive toll when many wheels are available: a single path rejection is insufficient, but a small parity projection simultaneously certifies a whole family. It neither establishes that actual primes obey cap 16 forever nor supplies the 14 ones needed by the current wall argument. The starting parity recurrence is the [adaptive staircase's original right-edge update](https://github.com/eliottcassidy2000/math/blob/9d418d4669b98497fde7b9db71926b5948d41600/research/euler-gilbreath-adaptive-staircase-integer-debt.md).

```js
(()=>{
function instance(){
 const N=100000,z=new Uint8Array(N),P=[];for(let p=2;p<N;p++)if(!z[p]){P.push(p);for(let x=p*p;x<N;x+=p)z[x]=1}
 const a=P.slice(1),V=new Uint8Array(a.length-1);
 for(let j=1;j<a.length;j++){let x=((a[j]-a[j-1])/2)&1;for(let i=0;i<j-1;i++){let y=V[i];V[i]=x;x^=y}V[j-1]=x}
 if(a.at(-1)!==99991||V.length!==9590)throw Error("seed");
 for(let t=0;t<108;t++){let u=0;for(let j=0;j<V.length;j++){let b=V[j];V[j]=u;u^=b}}
 const piv=Array(108).fill(0n),rhs=Array(108).fill(0),owner=Array(108).fill(0n);let rank=0;
 for(let j=9533;j<9590;j++){
  const r=j&127;let x=0n,h=V[j],tag=1n<<BigInt(j-9533);
  for(let s=0;s<108;s++)if((s&r)===s)x|=1n<<BigInt(107-s);
  for(let t=107;t>=0;t--)if(x>>BigInt(t)&1n){if(piv[t]){x^=piv[t];h^=rhs[t];tag^=owner[t]}else{piv[t]=x;rhs[t]=h;owner[t]=tag;rank++;break}}
  if(!x&&h)throw Error("inconsistent");
 }if(rank!==57)throw Error(rank);return {piv,rhs,P,owner};
}
const dat=instance();
function analyze(W,k){
 let {P,piv,rhs,owner}=dat;P=P.filter(p=>p>2&&p<=W);
 const S=[0];let eligible=1n;
 for(let x=1;x<=1728;x++)if(P.every(p=>(99991+2*x)%p)){if(x-S.at(-1)>16)break;S.push(x);eligible|=1n<<BigInt(x)}
 const longest=new Int16Array(S.length),start=Array.from({length:109},()=>0n);
 for(let i=S.length-1;i>=0;i--){
  for(let j=i+1;j<S.length&&S[j]-S[i]<=16;j++)longest[i]=Math.max(longest[i],1+longest[j]);
  for(let t=0;t<=108;t++)if(longest[i]+t>=108)start[t]|=1n<<BigInt(S[i]);
 }
 const col=Array(51+k).fill(0), generators=Array(57).fill(0);let target=0;
 for(let i=0;i<k;i++){
  for(let t=0;t<=51+i;t++)if(piv[51+i]>>BigInt(t)&1n)col[t]|=1<<i;
  for(let t=0;t<57;t++)if(owner[51+i]>>BigInt(t)&1n)generators[t]|=1<<i;
  target|=rhs[51+i]<<i;
 }
 const D=new Uint8Array(1<<k).fill(255),Q=new Uint32Array(1<<k);let a=0,b=1;D[0]=0;
 const gen=[...new Set(generators.filter(Boolean))];
 while(a<b){let v=Q[a++];for(const g of gen){const x=v^g;if(D[x]===255){D[x]=D[v]+1;Q[b++]=x;}}}
 let pre=Array(1<<k).fill(0n);pre[0]=1n;
 const join=R=>{R|=R<<2n;R|=R<<4n;return R|R<<8n};
 for(let t=0;t<51+k;t++){
  const next=Array(1<<k).fill(0n),good=eligible&start[t+1];
  for(let j=0;j<pre.length;j++)if(pre[j]){next[j]|=join(pre[j]<<2n)&good;next[j^col[t]]|=join(pre[j]<<1n)&good;}pre=next;
 }
 const counts=Array(40).fill(0);let min=255;
 for(let j=0;j<pre.length;j++)if(pre[j]){const d=D[j^target];counts[d]++;min=Math.min(min,d);}
 const SS=[];for(let i=0;i<pre.length;i++)if(pre[i])SS.push(i^target);
 const masks=[];let r=k+1;function pop(x){let n=0;for(;x;x&=x-1)n++;return n}
 for(let x=0;x<(1<<k);x++){let d=pop(x);if(d>r||SS.some(z=>!(z&x)))continue;if(d<r){r=d;masks.length=0}masks.push(x);}
 return [W,k,min,SS.length,r,masks.map(x=>Array.from({length:k},(_,i)=>i+52).filter((_,i)=>x>>i&1)), counts.slice(0,7)];
}
const a=analyze(137,11),b=analyze(197,11),c=analyze(131,11);
if(a[2]!==1||a[3]!==1923||a[4]!==9||JSON.stringify(a[5])!=="[[52,54,55,56,58,59,60,61,62],[52,54,56,57,58,59,60,61,62]]")throw Error("137");
if(b[2]!==1||b[3]!==1338||b[4]!==5||JSON.stringify(b[5])!=="[[56,57,58,59,60],[57,58,59,60,61],[58,59,60,61,62]]")throw Error("197");
if(c[2]!==0)throw Error("131 projection");
})();
```
