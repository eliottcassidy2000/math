# The next depth 117 is attainable, but costs exactly fourteen row-one flips

The apparent +15 rung after 72,87,102 does exist in the unscaled, positive row-one inverse model. It costs **14 arbitrary flips**, not eight and not necessarily adjacent pairs. The depth-117 template is all-prime admissible; no actual prime realization is asserted.

The top sign word and the lower flip exponents are

```text
10000010000111101010010100110101011011010110110110101011010001001110011010110010000010011010101001101110110010000010
108, 107, 89, 88, 68, 67, 51, 49, 48, 47, 44, 43, 41, 2
```

The word has 116 top decisions and the tape has 118 labels. All gaps are positive. Each prime through 118 misses a residue of the relative offsets (larger primes miss one by cardinality). In the flip list, isolated exponents coexist with adjacent pairs; in particular the final exponent 2 is allowed and changes the final inverse step.

## Lower bound by three named residue masks

Use the original exact positive recurrence and the five-prime wheel. Always include both marks of the initial gap, and keep a separate relative residue mask at each of 17,19,23. Reject a state if any mask becomes full; thus rejection does not depend on an absolute starting label. At most fourteen flips in row one are allowed, with no adjacency restriction. Peak population is 1,753,668 marked histories. Only five marked histories survive all three masks:

| lower flips | final least prime covering all offsets | marked histories |
|---:|---:|---:|
|13|29|1|
|13|31|2|
|14|29|1|
|14|none|1|

Thus thirteen flips cannot attain depth 117. This improves the [eight-flip exclusion](./gilbreath-four-pairs-depth-105-and-unrestricted-eight-veto-at-117.md) rather than repeating the search for paired words. It is only an exact threshold at this depth; it neither excludes deeper words with smaller budgets nor rules out exceptional actual primes in patterns that fail admissibility.

## Standalone forward mask bank

Use vals and ob from the [original inverse tape](./gilbreath-two-lower-inverse-flips-admissible-depth-72.md) for the final replay. The three masks are relative, while x mod 15015 is the possible absolute wheel phase. Both types of state are needed in this implementation.

```js
function explore(d,Budget,M=15015){
const gcd=(a,b)=>b?gcd(b,a%b):a,u=Uint8Array.from({length:M},(_,x)=>gcd(x,M)===1),NN=BigInt(M),ps=[1n];for(let i=1;i<=d;i++)ps.push(2n*ps[i-1]);
const mod=x=>Number((x%NN+NN)%NN),h0=ps[d]+1n,delta=mod(2n*h0),mod17=x=>Number((x%17n+17n)%17n);const mod19=x=>Number((x%19n+19n)%19n);const mod23=x=>Number((x%23n+23n)%23n);let A=[], sizes=[];
for(let i=0;i<M;i++)if(u[i]&&u[(i+delta)%M])A.push([i,h0,0n,0,0,"",[],0,1|(1<<mod17(2n*h0)),0,1|(1<<mod19(2n*h0)),0,1|(1<<mod23(2n*h0))]);
for(let p=d-1;p>=1;p--){
  const S=[],z=ps[p];
  for(let [x,h,D,b,pending,w,F,X,mask,Y,mask19,Z,mask23] of A)for(const s of [-1n,1n]){
    const h1=h+s*(z+D);if(h1<=0n)continue;const j=(x+2*M-2*mod(h1))%M;if(!u[j])continue;
    const y=(X+34-2*mod17(h1))%17,newMask=mask|(1<<y);if(newMask===131071)continue;
    const yy=(Y+38-2*mod19(h1))%19,new19=mask19|(1<<yy);if(new19===524287)continue; const zz=(Z+46-2*mod23(h1))%23,new23=mask23|(1<<zz);if(new23===8388607)continue; const w1=w+(s===1n?"1":"0");
    S.push([j,h1,D,b,0,w1,F,y,newMask,yy,new19,zz,new23]);if(p>1&&b<Budget)S.push([j,h1,D+z,b+1,0,w1,[...F,p],y,newMask,yy,new19,zz,new23]);
  }A=S;sizes.push(A.length);
}
return {A,sizes};
}
const {A,sizes}=explore(117,14);
const counts={}; let live=[];
for(const z of A){
 const o=ob(vals(117,z[5],z[6]));
 const key=z[3]+":"+(o[0]??"live");
 counts[key]=(counts[key]??0)+1;
 if(!o.length)live.push(z.slice(5,7));
}
if(A.length!==5||Math.max(...sizes)!==1753668||
   counts["13:29"]!==1||counts["13:31"]!==2||
   counts["14:29"]!==1||counts["14:live"]!==1||
   live[0][0]!=="10000010000111101010010100110101011011010110110110101011010001001110011010110010000010011010101001101110110010000010"||
   live[0][1].join()!=="108,107,89,88,68,67,51,49,48,47,44,43,41,2")throw Error("depth 117");
```
