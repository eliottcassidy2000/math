# Eight future appends from a height cap, without their integer carry word

The [hot-carry frontier](https://github.com/eliottcassidy2000/math/blob/cdee6d3394b8ad95902b9cd79968ecd8b410ef91/research/fermat-gilbreath-hot-carry-frontier-certificate-20261215.md) used the actual carry word. Gauss's [exact sparse variant](https://github.com/eliottcassidy2000/math/blob/af0a14aa7d5ef6316e729ca4262e681e9822be26/research/gilbreath-exact-sparse-hot-carry-transport.md) kept more hot-state information, still with that word supplied. Here the parity inputs are all unknown and all future integer carries may be adversarial below a cap. The transfer from the [marked Pascal read code](https://github.com/eliottcassidy2000/math/blob/32827e6489efb9535cc50f9097938c49ee80d4b6/research/gilbreath-moving-erasure-seam-first-four-column-correction.md) is the same finite residue clock, now used to take a worst-case integer-cooling count rather than assign a probability to future primes.

Fix an initial binary suffix of the half-gap right edge; keep its cutoff fixed on future appends. Every old entry in the entire right edge is at most M. If each future half-gap is at most B, every appended entry is at most H=max(M,B), because |a−b|≤max(a,b). In particular the marked incoming carry is bounded by H; no assumption on its parity or law is needed.

At old age s, propagate the binary seed with zero boundary bits to get a reference parity word. At spatial offset j, supplying other boundary bits flips its parity by a sum of some of
```
binom(j,0), binom(j,1), ..., binom(j,s−1) mod 2.
```
The bit injected at age i contributes binom(j,s−i), by prefix XOR and Pascal's identity; it starts as the constant word at age i. Equivalently its generating function is z^(s−i)/(1+z)^(s−i+1). Every such mask repeats on the least dyadic clock P≥s (P=1 at s=0). The binary baseline itself need not repeat.

Start with base offset b=0. At some step suppose all old entries at offsets j≥b are already known binary for **every** compatible continuation. The new entry at b is at most H, before consuming the old driver at b. In the old interval [b,k], ask that *every* allowable clock mask give at least H−1 ones. Then no matter which boundary word occurred, the new entry at k+1 and all later entries are binary. Set b:=k+1 and advance. Repeated success through T old rows certifies the half-gap endpoint at every one of the T appends. This is sufficient, not necessary: the minimum may use different masks at successive ages and the actual heat cap can be much lower. The majority-independent shortcut is to sum the smaller of the one and zero counts in each residue class, though the replay uses the sharper allowed mask span. A bound on the mathematical input B isn’t inferred from the parity data.

**The full prime-2 apex follows for this finite continuation.** The full first-difference row starts with 1 and then has twice the entries of the normalized odd-prime gap row. When a new even gap is appended, its new full apex is |2u−a|, where u is the new normalized endpoint and a is the previous full apex. If a=1 and u∈{0,1}, the next full apex is 1. Thus the certificate extends a verified full Gilbreath apex through all T appends under the gap cap, not just through a parity replay. It does not prove an unbounded gap cap or infinite availability of a passing suffix.

## Consecutive-prime replay

Take the cut just after the last >1 entry at each start. Among 3,235 starts through prime 30,000 with eight actual successors available, the forecast did not use those successors. Their gaps were read afterward only to check eligibility. Every seed's full apex is 1 by the exact normalized replay and the preceding identity.

| Cap B on half-gaps | Forecast passes | Actual eight-gap windows eligible | Both | Last start not certified under this cap |
|---:|---:|---:|---:|---:|
| 16 | 2925 | 2988 | 2686 | 2153 |
| 32 | 2644 | 3235 | 2644 | 4691 |
| 64 | 2094 | 3235 | 2094 | 9649 |

In particular, starting at 4,693 and every subsequent checked start, every sequence of eight positive even gap replacements at most 64 preserves the full apex; replacements need not be prime-realizable. A separate synthetic replay varied all incoming integers 0…H on 148 certifiable small binary seeds, with 72,569 append checks contradicting no certified endpoint. This is stronger than testing observed carry words, but finite and cap-conditional.

```js
function replay(N=30000,T=8,caps=[16,32,64]) {
const sieve=new Uint8Array(N+1),p=[];for(let n=2;n<=N;n++)if(!sieve[n]){p.push(n);for(let j=n*n;j<=N;j+=n)sieve[j]=1;}
const A=new Uint32Array(p.length),stats=caps.map(B=>({B,predict:0,eligible:0,actualCovered:0,firstCertified:null,lastMiss:null}));let L=0,starts=0;
const profiles=Array.from({length:T},(_,s)=>{let P=1;while(P<s)P*=2;return {P,masks:Array.from({length:1<<s},(_,word)=>{let q=0;for(let j=0;j<P;j++){let b=0;for(let r=0;r<s;r++)if(word>>r&1)b^=+((j&r)===r);q|=b<<j;}return q;})}});
function pass(ref,H) {
 let base=0;
 for(const {P,masks} of profiles) {
  if(base>=ref.length)return false;
  if(H>1){
   const live=masks.slice(),counter=new Int32Array(live.length);let k=live.length,j=base;
   for(;j<ref.length;j++){
    const shift=j&(P-1),bit=ref[j];
    for(let i=k-1;i>=0;i--)if((bit^(live[i]>>shift&1))&&++counter[i]===H-1){k--;live[i]=live[k];counter[i]=counter[k];}
    if(!k)break;
   }
   if(j===ref.length)return false;base=j+1;
  }
  const z=new Uint8Array(ref.length+1);for(let j=0;j<ref.length;j++)z[j+1]=z[j]^ref[j];ref=z;
 }
 return true;
}
for(let i=2;i<p.length;i++){
 let x=(p[i]-p[i-1])/2,h=-1,M=1;for(let j=0;j<=L;j++){let o=A[j];A[j]=x;if(x>1)h=j;M=Math.max(M,x);x=Math.abs(x-o);}
 L++;if(A[L-1]>1)throw Error("nonbinary terminal in exact seed replay");
 if(i+T>=p.length||h+1===L)continue;
 starts++;let actual=0;for(let j=i+1;j<=i+T;j++)actual=Math.max(actual,(p[j]-p[j-1])/2);
 const b=Uint8Array.from(A.slice(h+1,L)), cache=new Map();
 for(const row of stats){
  const eligible=actual<=row.B,H=Math.max(M,row.B);if(eligible)row.eligible++;
  if(!cache.has(H))cache.set(H,pass(b,H));
  if(!cache.get(H)){row.lastMiss=p[i];continue;}
  row.predict++;if(eligible)row.actualCovered++;
  if(row.firstCertified===null)row.firstCertified=p[i];
 }
}
return {starts,stats};
}
console.log(replay());
```
