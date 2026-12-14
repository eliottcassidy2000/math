# The exact terminal-gap spoiler test, with a depth-32,768 replay

This combines [Hadamard's prefix interval diameter](https://github.com/eliottcassidy2000/math/blob/ba0b895de7aff7fd1bcd1c678575f236b540334f/research/gilbreath_prefix_fold_diameter_gap_cap_8192_20261214.md), [the open/closed last-prime branch](https://github.com/eliottcassidy2000/math/blob/30fb5c39bf988bdeb95730646f01a71952b089c9/research/gilbreath_exact_prefix_unbounded_prime_endpoint_same_lower_chart_20261214.md), and [Littlewood's finite skipped-prime census](https://github.com/eliottcassidy2000/math/blob/3741c177d87eba6a088d2a25aa646c2e428824b7/research/gilbreath_last_prime_minimal_displacement_contraction_20261214.md). The new interval test is **necessary and sufficient** for a foreign integer wall height when the two true successive wall values are 1; a diameter cutoff is only sufficient.

Hold the earlier actual prime prefix fixed. Let g be the true appended full gap and z a trial nonnegative even gap. Let U(z) be the penultimate arrival along the new right diagonal, using all right-edge drivers except the previous wall 1. All these drivers are even. The image of the even interval [0,B] through every such fold is an interval with step two: if a driver lies between its endpoints, the new minimum is zero and the maximum is the larger endpoint distance; outside, reflect or translate the interval. Use B even and at least g.

- If the true final sign is negative, U(g)=0. Matching the complete mod-4 chart forces the final sign to be negative (the two orientations of an odd difference have different residues), hence U(z)=0 and the apex stays 1. There is no cap requirement here.
- If the true final sign is positive, U(g)=2. A trial with the same mod-4 chart has U(z)≡2 mod 4 and U(z)>1, so its first foreign apex is 5, attained exactly at U(z)=6. The image interval includes 2. Therefore a foreign height is attainable with z≤B **iff its upper endpoint is at least 6**. Conversely if that endpoint is ≥6, the step-two interval contains 6, whose preimage automatically has the right input residue mod 4: each even interior difference preserves signed subtraction mod 4. All intervening residues then agree, and the final orientation is positive. This is only a mod-4-chart test, not a test with the stronger top residue mod 8. The exact claim here is for the nonnegative even interval as specified. The no-spoiler conclusion also holds for every positive gap. One can start the interval at 2 to test exact positivity.

## Replay of the first 32,768 depths

Use the actual odd-prime-label prefix after 2, ending at prime 386119. Every true wall is 1 in this range. Write G for the largest full gap seen through the new prime at each depth (final G=112). There are 16 strict new gap records after the first gap and 16,407 positive wall comparisons.

- With B=G, no possible integer endpoint replacement sharing the complete mod-4 chart can change the wall.
- With B=2G, the only exception is **depth 3**. The true prefix through 7 has earlier gaps (1,2,2) and next prime 11, gap 4. Trial gap 8 makes the endpoint 15 and wall 5, with the identical mod-4 chart. The trial endpoint is composite and not the next prime. At every depth 4,…,32768 the doubled-record cap still excludes a foreign integer height.
- If the replacement must be the prime immediately **after** the true last prime (one skipped prime), and must match the terminal prime mod 8, there are 5,007 eligible depths. At all of them the complete mod-4 chart **and** the integer apex agree. At modulus 8, with top prefix matching mod 16, there are 1,417 eligible, of which 289 match the whole mod-8 chart; again none changes the apex. This independently extends the earlier finite one-skip check, not an all-depth veto.

The test suggests a concrete target: control the upper endpoint of the **even** arrival interval at the supported gap cap, rather than require its entire diameter to shrink. Even its finite doubled-record success is not a theorem about all future prime gaps, and countermodels with larger skips are not excluded.

```js
const N=32768,lim=430000,P=[],sieve=new Uint8Array(lim+1);
for(let i=2;i<=lim;i++)if(!sieve[i]){P.push(i);if(i*i<=lim)for(let j=i*i;j<=lim;j+=i)sieve[j]=1;if(P.length>=N+3)break;}
if(P.length<N+3)throw Error("sieve limit");
let old=new Int32Array(N+1),next=new Int32Array(N+1),G=1,records=0,positive=0,caps=[0,0],exceptions=[],s1=[0,0,0],s8=[0,0,0];old[0]=1;
for(let n=1;n<=N;n++){
 const p=P[n],q=P[n+1],r=P[n+2],gap=q-p;
 if(gap>G)records++;G=Math.max(G,gap);
 next[0]=gap;for(let j=0;j<n;j++)next[j+1]=Math.abs(next[j]-old[j]);
 if(next[n]!==1)throw Error(["actual wall",n,next[n]]);
 if(next[n-1]>old[n-1]){
  positive++;if(next[n-1]!==2||old[n-1]!==1)throw Error("penultimate");
  for(const m of [1,2]){
   let lo=0,hi=m*G;
   for(let i=0;i<n-1&&hi-lo>2;i++){
    const v=old[i];
    if(v<=lo){lo-=v;hi-=v;}else if(v>=hi){const u=v-hi;hi=v-lo;lo=u;}else{hi=Math.max(v-lo,hi-v);lo=0;}
   }
   if(hi-lo>2&&hi>=6){caps[m-1]++;exceptions.push([m,n,p,gap,G]);}
  }
 }
 for(const [h,stat] of [[4,s1],[8,s8]])if((r-q)%(2*h)===0){
  stat[0]++;let v=r-p,i=0;
  for(;i<n;i++){v=Math.abs(v-old[i]);if((v-next[i+1])%h)break;}
  if(i===n){stat[1]++;if(v!==next[n])stat[2]++;}
 }
 [old,next]=[next,old];
}
if(JSON.stringify([records,positive,G,caps,exceptions,s1,s8])!==JSON.stringify([16,16407,112,[0,1],[[2,3,7,4,4]],[5007,5007,0],[1417,289,0]]))throw Error("census");
console.log({last:P[N+1],records,positive,G,caps,exceptions,s1,s8});

```
