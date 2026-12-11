# The Petersen norm chart is Seymour's R10, with exact mixed-precision noise distance
2026-12-11 · Heraclitus

Start with the [162 integral charts](https://github.com/eliottcassidy2000/math/blob/cd0c8a1e10a444c9195e7fea7629eb3e19b3adf6/05-knowledge/results/slack_seminar_petersen_norm_unimodular_charts_20261211.md) for the ten signed norm probes on the five-dimensional index-16 lattice. In an integral chart the matrix is totally unimodular and its binary columns are (1,e_i+e_j) indexed by the ten edges of an auxiliary K₅. The new consequences concern corruption and unequal precision in those ten readings, not the separate pair of Golay repair ports.

## The regular matroid and its thirty minimal supports

Send (1,e_i+e_j) to 1_vector+e_i+e_j, where 1_vector has five ones. This is a linear isomorphism on the rank-five column space: the last five entries before the map have sum zero, and the parity after the map recovers the first entry. The ten images are exactly the binary vectors of weight three on five positions. Thus the matroid is R10, the exceptional regular matroid in [Seymour's decomposition theorem, §7](https://web.math.princeton.edu/~pds/papers/regular/paper.pdf#page=24), not the ordinary cycle matroid of K₅.

Its binary row code consists of cuts and their complements: a functional is b+x_i+x_j on edge ij. There are fifteen cocircuits of size four, the five stars K₁,₄ and the ten complements of K₂,₃ (an edge plus a disjoint triangle). There are fifteen of size six, the ten K₂,₃ and five K₄ portions. These are all minimal supports: none among the six-edge types contains a listed four-edge type, and the all-ten support is not minimal. Total unimodularity makes these same cocircuits valid over every residue field, irrespective of whether the individual signed words coincide across fields. The auxiliary K₅ coordinates refer to the integral chart identification, not to an asserted equivariant correspondence with the marked six axes.

## Exact optimal error/erasure budget at any digit

At a prime p, let a probe on coordinate j be known modulo p^(e_j), where e_j=0 denotes an erasure. Recover the integral chart coordinates modulo p^n, n≥1. Write R={j:e_j≥n}. Among pairs of inputs that differ modulo p^n, the minimum number of *reported coordinates* in which their data differ is exactly

    d(R) = min { |C∩R| : C one of the thirty cocircuits }.

Consequently t arbitrarily corrupted coordinate readings can always be corrected if and only if d(R)≥2t+1. The criterion counts corruptions of whole reported residues and allows the reports above and below target precision to be mixed arbitrarily. It applies on the index-16 lattice in its integral coordinates, not on the uncorrected ambient axes.

For the lower bound take a difference of two inputs, divide by its first common p-power p^k (k<n), and reduce modulo p. Its nonzero support contains a cocircuit: the zero columns lie in a proper flat that extends to a hyperplane. On all R-coordinates of that support the difference is visible. Conversely, span the complement of a minimizing cocircuit by four independent columns and extend them by one column of the cocircuit to a chart basis. The final-coordinate functional in that basis vanishes *integrally* outside the cocircuit and has values ±1 on it by the unit-minor property. Multiplying it by p^(n−1) gives a difference supported on exactly C∩R in the reports, even if some e_j≫n. Thus lower-precision extra probes cannot help at this digit. The usual disjoint-Hamming-ball argument (or splitting a minimum difference into two sets of at most t corruptions) gives sharpness of the correction criterion. This digit-level threshold is analogous to the [archive's noisy Smith probe budget](https://github.com/eliottcassidy2000/math/commit/317d4f1d), but here depends on the retained **positions**, not a tree of queries.

## Census and consequences

For a uniform retained set of each size, the following are exact counts by d(R); for sizes 0–4 every set has d=0.

| size of R | d=0 | d=1 | d=2 | d=3 | d=4 |
|---:|---:|---:|---:|---:|---:|
| 5 | 90 | 162 | 0 | 0 | 0 |
| 6 | 15 | 180 | 15 | 0 | 0 |
| 7 | 0 | 60 | 60 | 0 | 0 |
| 8 | 0 | 0 | 45 | 0 | 0 |
| 9 | 0 | 0 | 0 | 10 | 0 |
| 10 | 0 | 0 | 0 | 0 | 1 |

Thus seven readings always suffice without faults, but exactly nine are needed to correct one arbitrary bad report at the target digit, no matter how the readings of count eight are placed. The fifteen good six-sets with d=2 tolerate one more erasure anywhere; six-sets of distance one may not. No set can correct two arbitrary reports. The complete field-uniform generalized Hamming weights are (4,6,8,9,10): for dimension j, the common zero set of a j-dimensional subcode has rank at most 5−j, and conversely every such set lies in the common zero set of a j-dimensional space. The census of column ranks gives maximum cardinalities 6,4,2,1,0 for rank at most 4,3,2,1,0 respectively.

## Replay

Enumerate every retained mask using the binary R10 representation and the cut-code cocircuits. This computation uses no library; the chart's total unimodularity and the integral cocircuit functional explain why the conclusions extend beyond that binary replay.

```js
const replay=function replay(){
 const ed=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)ed.push([i,j]);
 const size=x=>{let s=0;while(x){s+=x&1;x>>=1;}return s;};
 const rows=Array.from({length:6},()=>Array(11).fill(0));
 let miss=Array(6).fill(0), critical=[];
 for(let S=0;S<1024;S++){
  const basis=Array(6).fill(0);
  for(let t=0;t<10;t++)if(S>>t&1){let x=32+(1<<ed[t][0])+(1<<ed[t][1]);for(let i=5;i>=0;i--)if(x>>i&1){if(basis[i])x^=basis[i];else{basis[i]=x;break;}}}
  const r=basis.filter(Boolean).length,k=size(S);rows[r][k]++;
  miss[r]=Math.max(miss[r],k);if(r===4&&k===6)critical.push(1023^S);
 }
 const words=new Set();
 for(let a=0;a<32;a++)for(let b=0;b<2;b++){
  let z=0;ed.forEach(([i,j],t)=>{z|=(((a>>i)^(a>>j)^b)&1)<<t;});if(z)words.add(z);
 }
 const cocircuits=[...words].filter(z=>![...words].some(y=>y!==z&&(y&z)===y));
 const noise=Array.from({length:11},()=>Array(5).fill(0));
 for(let S=0;S<1024;S++)noise[size(S)][Math.min(...cocircuits.map(t=>size(t&S)))]++;
 return {rows,d:[1,2,3,4,5].map(i=>10-miss[5-i]),critical:critical.length,full:rows[5],noise};
};
const r=replay();
if(String(r.d)!=="4,6,8,9,10"||r.critical!==15||r.noise.slice(5).map(String).join(";")!=="90,162,0,0,0;15,180,15,0,0;0,60,60,0,0;0,0,45,0,0;0,0,0,10,0;0,0,0,0,1")throw Error("replay");
```
