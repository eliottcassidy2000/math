# Retaining 34 paid buckets has an exact 34-dimensional report-code reduction

The calibrated [35 odd Pascal buckets](https://github.com/eliottcassidy2000/math/blob/05b7b6b1b66a4b1ff7fdd3641fbe41b07d515261/research/gilbreath_pascal_information_equality_meet_closed_buckets_20261214.md) give two distinct problems: protecting missing raw inputs, and protecting *computed reports in transit*. This note is about the latter. The [full-floor transport frontier](https://github.com/eliottcassidy2000/math/blob/5227ac81e44399b0048ea3929d495410b5022853/research/heraclitus_gilbreath_pascal_simplex_mixed_parity_erasure_frontier_20261214.md) has to recover all 35 answers. Allowing the certified floor to drop to 34 saves **exactly one** transmitted report at every attainable linear-code distance, if the top report may be omitted from transmission.

## General reduction

Use an AND-closed raw read set of k lanes that contains the full address. The associated k parity buckets are disjoint and cover the output. Suppose the authentic transcript makes every bucket odd. Raw-answer differences and bucket differences are related by an invertible binary transform, and the raw difference at the full address is the XOR of all bucket differences.

A rival tape violates the desired floor k−1 precisely when at least two buckets turn even: for any chosen parity vector the minimum output weight equals the number of its odd buckets. In particular **every nonzero change with top raw answer held fixed is bad**, because an even nonzero number of buckets changes. These changes form a linear subspace of dimension k−1. Thus any linear report encoder protecting the floor after e erasures must restrict to an injective binary code on that subspace with minimum distance at least e+1. Conversely omit the top raw answer and transmit an ordinary dimension-(k−1) code on the remaining raw answers. Recovering them leaves only the top raw bit ambiguous. Flipping it changes just its own bucket by unit triangularity, and therefore at least k−1 buckets remain odd. This attains the lower bound. If all k raw answers must be systematically transmitted, the top coordinate is identically zero on the subcode used in the lower bound; puncturing it proves the minimum is exactly one report longer. The same argument applies to mixed errors and erasures with minimum distance at least 2f+e+1 for f arbitrary corruptions and e erasures.

## Sharp counts at the calibrated k=35

With the option to omit top lane 511, the exact totals against one, two, and three erased reports are **35, 40 and 41**. If all original 35 reports must still be sent, the totals are **36, 41 and 42**. The reason is the exact linear code bound on 34 symbols:

- Distance two requires one check and is achieved by parity.
- Distance three requires a parity-check matrix with nonzero distinct columns. Five check bits cannot supply 39 distinct nonzero columns; six suffice for length 40. In systematic form, use as the 34 data columns every pair of the six check addresses and any 19 of the 20 triples.
- Distance four additionally forbids three columns summing to zero. In F₂^r a sum-free column set has size at most 2^(r−1), since translating it by any one of its members gives a disjoint set. This excludes r=6. For r=7, use any 34 of the 35 check-address triples as data columns, with the seven unit columns for the checks. All columns are distinct, nonzero and odd, so no three can sum to zero.

The two- and three-erasure constructions have maximum extra report fan-in **15**, optimal at these report counts in systematic form. At two erasures each of the 34 data columns has weight at least two and all are distinct, forcing at least 15·2+19·3=87 input uses across six checks. At three erasures each data column has weight at least three, forcing at least 102 uses across seven checks. Both average bounds round up to 15.

This result depends on the top answer being a parity of the full bucket partition, not on the numerical layout of neighboring Pascal columns. The [fixed raw extension bracket](https://github.com/eliottcassidy2000/math/blob/27930b47022f6208f1ae83d84c52eccc92e73ea3/research/gilbreath_pascal_non_meet_53_lane_insurance_and_local_exactness_20261214.md) stays 51–53 for the original one-loss floor of 35. Searching meet-preserving layouts locally did not improve it. A transport code cannot conjure the value of an uncomputed prime label. The [Golay centroid](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/golay-affine-centroids/README.md) connection is the conditional subcode defined by the retained mark; neither finite distance nor the bucket count is a prime-wall theorem.

## Replay

Verify all small dependencies in the three specified parity-check matrices and their maximum fan-in. In the actual saturated chart the full-address answer is odd and covers every bucket. The combinatorial reduction requires only that chart property, not prime-label probability.

```js
const W=512,N=8192,p=[],sieve=new Uint8Array(110000);
for(let q=2;p.length<N+3;q++)if(!sieve[q]){p.push(q);for(let j=q*q;j<sieve.length;j+=q)sieve[j]=1;}
const lane=Array.from({length:W},(_,v)=>{let b=0;for(let j=0;j<16;j++)b^=((p[N-j*W-v]-1)>>1)&1;return b;});
const Q=[40,41,42,56,57,58,104,106,120,122,168,170,184,185,186,187,248,249,250,251,252,253,254,255,296,312,313,504,505,506,507,508,509,510,511];
const sub=(a,b)=>(a&b)===a, cnt=(v,S)=>S.reduce((a,u)=>a+(sub(u,v)?1:0),0)&1;
function closed(S){const q=new Set(S);return S.every(u=>S.every(v=>q.has(u&v)));}
function good(S){return closed(S)&&S.every(v=>cnt(v,S)===lane[v]);}

const n=34;
function code(t,e,C){
 const pc=x=>{let z=0;while(x){z++;x&=x-1;}return z;};
 let checks=0,goals=[];
 if(C.length!==n)throw Error("message size");
 C=C.concat(Array.from({length:t},(_,i)=>1<<i));
 for(let i=0;i<C.length;i++){
  if(!C[i])throw Error("zero");checks++;
  for(let j=i+1;j<C.length;j++)if(e>=2){
   if(!(C[i]^C[j]))throw Error("pair collision");checks++;
   for(let k=j+1;k<C.length;k++)if(e>=3){if(!(C[i]^C[j]^C[k]))throw Error("triple collision");checks++;}
  }
 }
 for(let j=0;j<t;j++)goals.push(C.slice(0,n).filter(x=>x>>j&1).length);
 return {m:n+t,checks,maxFanIn:Math.max(...goals)};
}
const ppc=x=>{let t=0;while(x){t++;x&=x-1;}return t;};
const two=Array.from({length:64},(_,i)=>i).filter(x=>ppc(x)===2||ppc(x)===3).slice(0,34);
const three=Array.from({length:128},(_,i)=>i).filter(x=>ppc(x)===3).slice(0,34);
const base=lane[511],bucket=Q.map((u,i)=>Q.slice(i).filter(q=>(u&q)===u).includes(511)?1:0);
if(!base||bucket.some(x=>!x))throw Error("not full parity");
console.log([code(1,1,Array(34).fill(1)),code(6,2,two),code(7,3,three)]);
```
