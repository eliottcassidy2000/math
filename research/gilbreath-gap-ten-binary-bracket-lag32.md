# Binary cutoff for raw gaps at most ten, with an all-wheel lower witness

**Result.** For a block of primes all above 31 with raw gaps at most ten, the absolute-difference triangle of its normalized gaps is binary by cut **64**. A separate explicit offset pattern admissible at every prime survives at height two through cut **39**. The binary cutoff in the prime-wheel model therefore lies between **40 and 64**, inclusive. The lower witness is an unconditional congruence calculation, not an unconditional claim about consecutive primes.

## Prime-colour carrier

For odd primes let b_j=(p_j−1)/2 mod 2, the bit encoding the class of p_j modulo four. The normalized gap g_j=(p_(j+1)−p_j)/2−1 has parity b_(j+1)+b_j+1, and absolute differences reduce to XOR. For k≥1 the parity of row 2^k−1 at j is therefore b_j+b_(j+2^k), since in characteristic two (1+S)^(2^k)=1+S^(2^k), where S is the forward shift.

The [height-three cutoff](https://github.com/eliottcassidy2000/math/blob/b1cdd6349d5652e744ac8e516c64a64fcd090896/research/gilbreath_gap_ten_exact_height_three_wheel_cutoff_20261213.md) gives cap two at cut 31. A later apex of height two requires every cut-31 ancestor to be 0 or 2, by the extreme-ancestor lemma. Thus the original prime colours must agree at lag 32 wherever both are present. Equivalently the gap parities repeat at lag 32. The [proper-period analysis](https://github.com/eliottcassidy2000/math/commit/e49b7948bf4710151a12e64e63ed647ec98fb1b0) rules out smaller dyadic repeats at short lengths. Our check allows all 32 phases, and imposes no periodic continuation beyond the segment. The colour test is necessary, not sufficient for a surviving height-two apex.

## All-phase finite certificate

Build the graph on unit residues mod 510510 (primes 2 through 17), with forward increments 2,4,6,8,10 whenever the destination is a unit. Boolean dp[t][r] certifies that residue r starts some t-edge path. Search from each viable residue. Keep cumulative offsets A[j], comparing A[j] and A[j−32] modulo four as each endpoint arrives. In parallel track offsets covered mod 19,23,29,31. Full coverage of any of these primes rejects a prefix, since no translate can avoid that divisor and extending a prefix only adds classes. The local tests are exactly the finite wheel tests by CRT. Descending the graph enumerates all possible paths that could pass them; no signs or actual prime-gap distribution are assumed.

For 65 starting gaps the code visits 63,776,966 surviving partial prefixes, counted with their mod-510510 phase, and no complete parity-legal path. This rules out height two at cut 64. Later cuts preserve the cap. Without the extra prime tests above 17, a separate search at 80 gaps visits 36,822,274 prefixes without a parity survivor, giving cut 79 above 17 alone.

## Lower witness

The normalized starting word is `3212343431043434340404340404321012343432`. Row 30 is `1111111113`, and row 31 is `000000002`. The pulse rides the right boundary and gives apex 2 at cut 39. The starting word contains the earlier height-three witness as a suffix. Thus even a perfect classification of second-row 0/2 strips would miss this survivor: the endpoint first descends from 3, rather than starting inside the height-two band.

The 41 offsets span 284. Their coverage at primes (2,3,5,7,11,13,17,19,23,29,31,37,41) is respectively (1,2,4,6,10,12,16,18,21,27,25,32,30). Larger primes have more classes than there are sites. This proves all-wheel admissibility. Under Dickson's conjecture it can occur infinitely often as a consecutive-prime block: assign separate fresh primes greater than 284 to the skipped even offsets and use CRT before applying Dickson to the designated offsets. The fresh primes force only the skipped offsets composite, while the linear forms for the designated offsets remain admissible.

## Replay

```js
const M = 510510, ok = new Uint8Array(M).fill(1), U = [];
for (const p of [2,3,5,7,11,13,17]) for(let j=0;j<M;j+=p)ok[j]=0;
for(let j=1;j<M;j+=2)if(ok[j])U.push(j);
function search(n){
  const dp=[ok], offsets=new Uint16Array(n+1);
  for(let k=1;k<=n;k++){
    const a=dp[k-1], b=new Uint8Array(M);
    for(const i of U)for(let d=2;d<=10;d+=2)if(a[(i+d)%M]){b[i]=1;break;}
    dp.push(b);
  }
  const B=[19,23,29,31].map(p=>Array.from({length:10*n+1},(_,j)=>1<<(j%p)));
  let nodes=0, survivors=0;
  function visit(i,j,m19,m23,m29,m31){
    nodes++;
    if(j===n){survivors++;return;}
    for(let d=2;d<=10;d+=2){
      const s=(i+d)%M, v=offsets[j]+d;
      if(!dp[n-j-1][s] || (j>=31 && ((v-offsets[j-31])&3)))continue;
      const a=m19|B[0][v],b=m23|B[1][v],c=m29|B[2][v],e=m31|B[3][v];
      if(a===524287||b===8388607||c===536870911||e===2147483647)continue;
      offsets[j+1]=v; visit(s,j+1,a,b,c,e);
    }
  }
  for(const i of U)if(dp[n][i])visit(i,0,1,1,1,1);
  return {nodes,survivors};
}
const r=search(65);
if(r.nodes!==63776966||r.survivors!==0)throw Error(JSON.stringify(r));
const w="3212343431043434340404340404321012343432", ps=[2,3,5,7,11,13,17,19,23,29,31,37,41];
let a=[...w].map(Number), A=[0], rows=[];
for(const x of a)A.push(A.at(-1)+2*(x+1));
while(a.length){rows.push(a.join(""));a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));}
if(rows[30]!=="1111111113"||rows[31]!=="000000002"||rows[39]!=="2"
   ||ps.some(q=>new Set(A.map(x=>x%q)).size===q))throw Error("witness");
console.log(r,ps.map(q=>new Set(A.map(x=>x%q)).size));
```

## Inference boundary

The immediate open test is the exact cutoff: if a shorter parity-legal path is found, compute the actual 0/2 tape and its Lucas bit, rather than counting admissible paths as survivors. Arbitrary gaps and the special left edge starting at 3 remain outside the bound.