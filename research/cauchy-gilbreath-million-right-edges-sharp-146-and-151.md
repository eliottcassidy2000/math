# Sharp moving-edge cutoffs 146 and 151 on a million prime appends

On the first **1,048,576 consecutive half-gap appends from 3**, ending at 16,290,089, the [truncated no-overload certificate](https://github.com/eliottcassidy2000/math/blob/a62ddc38acc4acd09c5d3ffc449cf4c6b9c2e82d/research/hadamard-gilbreath-million-right-edges-window600.js) can replace its cutoffs **(200,600) by (146,151)**. These are the sharp constants separately for this particular horizontal binary-row plus right-edge prefix-mass certificate. This does not prove either bound on the infinite tape.

* The last nonbinary row is 145, with value 2 at append 733721, prime 11116219. Every entry of row 146 is binary; binary rows remain binary under the absolute difference rule. Since that witness would be binary if any earlier row were binary, 146 is minimal.
* At the edge ending at prime 11116307 (append 733725), the no-overload test needs prefix mass 126. The first 150 drivers give 125; the first 151 give 126. This is the unique width-151 case in the scan. Every other edge needs at most 150 values; the next-gap cap alone never needs more than 140.

## Formula and partial raw reads

Let P(k) be the sum of the first k right-edge drivers and write d_i=P(i+1)−P(i). If one has certified the horizontal binary row H, the unknown drivers at depths at least H cannot individually overload. A sufficient prefix test with no estimate on the discarded positive mass is exactly

    P(k) >= max(nextHalfGap - 1, max_{i < H and d_i > 1}(P(i)+2d_i-1), 0).

This directly inverts [the last-overload inequality](https://github.com/eliottcassidy2000/math/blob/2bde3009d022b9a6c77089067b7e29c33a89973f/research/fermat-gilbreath-last-overload-exact-right-interval.md). The smallest width is a monotone lower-bound search in P; the driver that makes 150 insufficient is not a failure of the true append.

With the binary-row check supplied, the per-append mass test can use **146 recent exact half-gaps and parity only for the up to five older half-gaps** involved in the 151-wide edge. Indeed each hot candidate d_i for i<146 depends on only i+1 raw gaps. For i≥146, the driver is its parity, given by the XOR of raw half-gap parities at offsets j with j bitwise-contained in i, since absolute difference is XOR modulo two and the binomial coefficients obey Pascal's recursion. This is a per-edge statement conditional on the separately certified binary row; it is not a reconstruction of the entire prime tape from those coarser observations. It also separates the moving binary entry from the tail mass, as in [the exact renewal-mass lemma](https://github.com/eliottcassidy2000/math/blob/3c8255f4727a0aa0f481f4476e3cc446d8ffb115/research/lagrange-gilbreath-right-edge-binary-tail-renewal-mass.md).

## Replay

Here the wider update merely lets the verifier price every candidate prefix independently of the eventual 151 claim.

```js
const Q=1<<20,W=600,N=18000000,s=new Uint8Array(N+1),P=new Int32Array(Q+2);
for(let i=2;i*i<=N;i++)if(!s[i])for(let j=i*i;j<=N;j+=i)s[j]=1;
let n=0;
for(let i=3;n<P.length&&i<=N;i+=2)if(!s[i])P[n++]=i;
if(n!==P.length||P[Q]!==16290089)throw Error("sieve");
const edge=new Int32Array(W),pref=new Int32Array(W+1);
let hmax=-1,kmax=0,kcap=0,hWitness=[],kWitness=[],ties=0;
for(let j=0;j<Q;j++){
 const x=(P[j+1]-P[j])/2,xnext=j+1<Q?(P[j+2]-P[j+1])/2:0,w=Math.min(j+1,W);
 let y=x,needO=0,hot=-1;
 for(let i=0;i<w;i++){
  const old=edge[i];edge[i]=y;
  if(y>1){hot=i;needO=Math.max(needO,pref[i]+2*y-1);}
  pref[i+1]=pref[i]+y;y=Math.abs(old-y);
 }
 if(hot>hmax){hmax=hot;hWitness=[j+1,P[j+1],edge[hot]];}
 if(pref[w]<Math.max(needO,xnext-1))throw Error("prefix insufficient");
 function lb(q){let a=0,b=w;while(a<b){const m=(a+b)>>1;if(pref[m]>=q)b=m;else a=m+1;}return a;}
 const kc=lb(xnext-1),ko=lb(needO),k=Math.max(kc,ko);
 kcap=Math.max(kcap,kc);
 if(k>kmax){kmax=k;kWitness=[j+1,P[j+1],needO,pref[k-1],pref[k]];ties=1;}
 else if(k===kmax)ties++;
}
if(hmax!==145||hWitness.join()!=="733721,11116219,2"||kmax!==151||kcap!==140||
   kWitness.join()!=="733725,11116307,126,125,126"||ties!==1)throw Error("frontier");
```
