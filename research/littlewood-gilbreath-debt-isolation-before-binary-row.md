# Isolating the 30-million append debts before constructing the binary row

The [full interval certificate](https://github.com/eliottcassidy2000/math/blob/1ce0ae708a491a135ae47ae9de2bc758a729dd03/research/littlewood-gilbreath-full-append-interval-through-30-million.md) used rows 0–169, identifying row 161 as globally binary. [The previous sparse replay](https://github.com/eliottcassidy2000/abstract-structures/blob/930d321d1adfb0d6d4845e27299ab3172eec9443/concepts/exact-vs-noisy-traces/sharp-joint-atom-floor-at-early-plateau-and-dyadic-append-typeset.md) begins after constructing row 161 and uses 32 cells from it to finish twelve columns. One can instead stop the full construction at row **160**, isolate exactly **21** debts immediately, and pay all of them with just **42 distinct named cells of row 160**, counting the six necessary-to-check numerical neighbor comparisons used in this certificate. No full later row is built.

1. While scanning row 160 record its three entries >1, all equal to 2. Their zero-based addresses are 1094263, 1319787, 1319791. All six neighboring pairs have values (1,2) or (2,1). Every other pair was already binary, so row 161 is certified binary without evaluating a full row 161. This freezes the exact thresholds for all append columns.
2. The partial sum through row 160 marks 21 prefixes, each lacking between one and four units against its final threshold. Every other column is certified immediately.
3. For each of the 21 columns compute the exact parity of its additional cells only until its debt is paid. Starting with row 160, a cell t rows later is the XOR of the input parity bits at the submasks of t. The resulting value is exact because it is in row 161 or later, now known binary. At most nine additional depths are used. The union of addresses needed for the parity calculations has size 41; together with the hot-neighbor checks it has size 42. Alternatively use 144 distinct raw prime-gap parities to compute the same deeper cells directly.

This answers the finite pre-row-161 isolation question. It still scans full rows through 160, does not claim 42 is the minimum, and does not remove the asymptotic need for an actual-prime cooling argument.

## Replay

```js

function debt(N,D){
 const sieve=new Uint8Array(N+1), primes=[];
 for(let n=2;n<=N;n++)if(!sieve[n]){primes.push(n);for(let j=n*n;j<=N;j+=n)sieve[j]=1;}
 const G=Uint8Array.from(primes.slice(2),(v,i)=>(v-primes[i+1])/2),a=G.slice(),L=G.length;
 const B=new Int32Array(L),S=new Int32Array(L);
 let hot=[];
 for(let d=0;d<=D;d++){
   const n=L-d;
   for(let i=0;i<n;i++){
     const x=a[i],j=i+d;
     if(x>1){const v=S[j]+2*x-1;if(v>B[j])B[j]=v;if(d===D)hot.push([i,x]);}
     S[j]+=x;
     if(d<D&&i+1<n)a[i]=Math.abs(a[i+1]-x);
   }
 }
 const pair=new Set();
 const last=L-D-1;
 for(const [i,v] of hot){if(i)pair.add(i-1);if(i<last)pair.add(i);}
 for(const x of pair)if(Math.abs(a[x+1]-a[x])>1)throw Error("binary row unproved");
 let unresolved=[], observed=[], raw=new Set(),marked160=new Set(),cert=0, pop161=new Set();
 for(let j=0;j<L-1;j++){
   const need=Math.max(B[j],G[j+1]-1);
   if(S[j]>=need)continue;
   const amount=need-S[j];
   unresolved.push([j,primes[j+2],amount]);
   let pay=0;
   for(let d=D+1;d<=j;d++){
     let f=0,i=j-d;
     for(let s=d;;s=(s-1)&d){raw.add(i+s);f^=G[i+s]&1;if(!s)break;}
     let check=0,t=d-D;for(let s=t;;s=(s-1)&t){marked160.add(i+s);check^=a[i+s]&1;if(!s)break;}
     if(check!==f)throw Error("parity mismatch");
     if(d===D+1)pop161.add(i);
     pay+=f;
     if(pay>=amount){observed.push([j,d,amount]);cert++;break;}
   }
 }
 if(cert!==unresolved.length)throw Error("some debts remain");
 for(const x of pair){marked160.add(x);marked160.add(x+1);}
 return {marked160:marked160.size,hot,neighbors:[...pair].map(x=>[x,a[x],a[x+1]]),unresolved,observed,raw:raw.size,depth161:pop161.size,L};
}
const z=debt(30000000,160);
if(z.hot.length!==3 || z.neighbors.length!==6 || z.unresolved.length!==21 ||
 z.marked160!==42 || z.raw!==144 || Math.max(...z.observed.map(x=>x[1]))!==169)
 throw Error(JSON.stringify(z));
```
