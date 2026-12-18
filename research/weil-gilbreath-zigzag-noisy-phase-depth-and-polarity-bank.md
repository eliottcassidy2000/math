# Reading phase, depth and polarity on the genuine prime parity triangle

This is a finite transfer of the [Rule 30 noisy phase-bank problem](https://github.com/eliottcassidy2000/abstract-structures/blob/1304aa6d6f062fdff8c179d86911d660289235f0/abstract-concepts/rule30-adaptive-one-lie-exact-phase-budget.md), not a claim that primes follow Rule 30. The offsets below are fixed physical sites and need not be queried adaptively.

Let p_0=3, p_1=5, … be the consecutive odd primes. The base input is b_i=((p_(i+1)−p_i)/2) mod 2; the depth-d binary row is (1+S)^d b over F₂ for the forward shift S. These are precisely the parities of the genuine absolute-difference rows because absolute differences become XOR modulo two.

An unknown state consists of (i,d,s), where 0≤i<131072 is the start rank, d∈{0,1,2,3,4,7,8,15,16} is the depth, and s∈{0,1} is a deliberately unknown global complement. The probe at offset j reports the bit at i+j of that row, XOR s, except for any specified faults. **An explicit fixed bank of 48 offsets corrects one wrong bit. A bank of 52 offsets corrects one wrong bit even if another response is erased and flagged.** Both identify the entire tuple, among 2,359,296 states, without repeating offsets. This does not assume a random model for the prime parities, and **there is no cyclic wraparound**. The last needed sieve endpoint used in the replay is the genuine odd prime 3,681,451.

## Exact guarantees and limitations

The signed code includes both words for every base pair (i,d), one the complement of the other. For two distinct base pairs whose clean uncomplemented distance is h, the potentially small distances are h and q−h, where q is the number of queries. The self-complement distance is q. This is why checking uncomplemented distances alone would not suffice. In the Rule 30 pivot, translating by half a period complements the entire tape; there the extra polarity would be exactly ambiguous. The finite prime code has no such alias in the certified banks.

At distance ≥3, two single-error balls do not meet. At distance ≥4, puncturing a flagged erased coordinate preserves distance ≥3. A general sphere count gives lower bound 26 for one wrong bit on the signed state space (even adaptively), and 27 with a flagged erasure forced on the first read. These are lower bounds, not claims that the two fixed constructions are optimal.

## Exact replay

Partition each **initial** bank into two halves. Any pair of distance at most three has a half at distance at most one. For each half report, bucket earlier states by their exact uncomplemented word. Test its exact word and each one-bit flip, also with a full complement, then compute the whole signed distance. This retrieves every dangerous pair, not a random sample. Adding coordinates only increases each prescribed signed distance, so for each bank the final repairs need test only these enumerated pairs. Counts refer to unordered pairs of base states together with the same/opposite polarity relation, grouping the two copies under global complement.

```js
const N=1<<17, V=[0,1,2,3,4,7,8,15,16], X=5000000;
const S=new Uint8Array((X+1)>>1);
for(let p=3;p*p<=X;p+=2)if(!S[p>>1])
  for(let y=p*p;y<=X;y+=2*p)S[y>>1]=1;
const row=new Uint8Array(2*N+16), rows=[];
let end=3,j=0;
for(let p=5;p<=X;p+=2)if(!S[p>>1]){
  row[j++]=((p-end)>>1)&1;end=p;
  if(j===row.length)break;
}
if(end!==3681451||j!==row.length)throw Error("bad prime endpoint");
for(let d=0;d<=16;d++){
  if(V.includes(d))rows.push(row.slice());
  for(let i=0;i+1<row.length-d;i++)row[i]^=row[i+1];
}
const M=N*rows.length,A=new Uint32Array(M),B=new Uint32Array(M),pre=new Uint32Array(M);
const pc=x=>{x-=((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);
 return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;};
const bit=(i,a)=>rows[i>>>17][(i&(N-1))+a];
function certify(bank,start,d,expected){
 if(new Set(bank).size!==bank.length)throw Error("duplicate offset");
 const mid=start>>1;
 for(let i=0;i<M;i++){
  let a=0,b=0;
  for(let j=0;j<mid;j++)a|=bit(i,bank[j])<<j;
  for(let j=mid;j<start;j++)b|=bit(i,bank[j])<<(j-mid);
  A[i]=a;B[i]=b;
 }
 const all=new Map;
 for(let side=0;side<2;side++){
  const w=side?B:A,k=side?start-mid:mid,mask=(1<<k)-1,H=new Uint32Array(1<<k);
  for(let i=0;i<M;i++){
   for(let s=0;s<2;s++){
    const z=s?w[i]^mask:w[i];
    for(let h=-1;h<k;h++){
     let p=H[h<0?z:z^(1<<h)];
     while(p){
      const a=p-1;
      let dist=pc(A[a]^A[i])+pc(B[a]^B[i]);
      if(s)dist=start-dist;
      if(dist<d)all.set((a*M+i)*2+s,[a,i,s,d-dist]);
      p=pre[a];
     }
    }
   }
   pre[i]=H[w[i]];H[w[i]]=i+1;
  }
 }
 let bad=[...all.values()],counts=[bad.length];
 for(const j of bank.slice(start)){
  for(const z of bad)z[3]-=bit(z[0],j)^bit(z[1],j)^z[2];
  bad=bad.filter(z=>z[3]>0);counts.push(bad.length);
 }
 if(counts.join()!==expected.join()||bad.length)throw Error(counts.join());
 return counts;
}
const one=[124479,116267,84575,3009,16524,84495,4951,102608,128630,123017,21451,124733,52527,42250,127789,79650,105146,119227,52681,35658,29793,44851,42226,49523,9039,10280,20117,103285,123912,37793,76732,4912,105860,37259,75148,42889,12571,98631,9724,38446,78592,96683,38156,128763,120087,126144,48494,5];
const mixed=[44204,48210,36158,51020,120315,50147,21358,60701,89316,38822,67873,85302,57825,31573,103800,113999,21862,60959,114186,22346,7383,91538,81031,75049,113615,69106,93207,92512,30685,123722,38963,54020,15945,72901,69684,80442,33998,103348,123110,24236,41535,66518,68592,16370,46591,30634,58263,103463,3733,5654,1371,0];
console.log(certify(one,46,3,[19,2,0]));
console.log(certify(mixed,49,4,[49,12,2,0]));
```

The [golden transfer audit](https://github.com/eliottcassidy2000/math/blob/723863c754c324ae8011df893f3f98e806d28fe7/01-canon/theorems/THM-224-golden-exceptional-points.md) distinguishes a named coupling from an unlabeled spectrum; here depth is a named parameter of the state. The [six-rail invoice](https://github.com/eliottcassidy2000/math/blob/7f7bea5470c5190ca6d3e2e8416aa6d625873e42/01-canon/theorems/THM-2607-constant-six-rail-boundary-holonomy-invoice.md) separates physical endpoints from a circular quotient; here a wrapped prime tape would change the carrier. The [aliquot parity bridge](https://github.com/eliottcassidy2000/math/blob/e399906e950d179f6a618d2ef2ca902a78aeccf5/05-knowledge/results/number_tournament_bridges_20261014.md) distinguishes an exact binary shadow from its integer dynamics. No claim about actual row heights, arbitrary data beyond this prefix, or Gilbreath’s conjecture follows from the code distances.
