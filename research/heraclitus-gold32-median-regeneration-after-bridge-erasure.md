# One surviving Gold32 gate regenerates all missing gates by majority

The [physical bridge-erasure law](https://github.com/eliottcassidy2000/math/blob/5319e8950e7b0be6469996bea07daed1ea9efdd5/research/heraclitus-gold32-bridge-erasure-hamming-face-law.md) distinguishes which optimal pairs need a longer path when a stored gate is deleted. By contrast, Hadamard's [comparison tournament median completion](https://github.com/eliottcassidy2000/math/blob/ef8d37d9506a2a96de6275bf7b0a8246397347d1/research/hadamard-gold32-minimal-comparison-median-completion.md) has an exact one-gate threshold. Keep all minimum-regret orders and any nonempty subset of the bridge register. In **one simultaneous round of coordinatewise three-input majority**, all missing gates and all cyclic additions return. The resulting median completion is unchanged: 70 core tournaments, 140 with the free tail. With zero surviving gates, both physical and completed one-bit graphs stay disconnected, and the completed constituent sizes are 4 and 64 on the core, 8 and 128 with the tail.

A gate consists of a fixed intermediate comparison word on the two corridor bits, and a free binary signature on one (or two with the tail) named coordinate pairs. For any desired signature g, choose the two optimal boundary orders with signature g, one on each side, along with any surviving gate. The two optimal orders agree on every coordinate except the two corridor bits, where they are the two ends of the strip. Their majority with the surviving gate takes the corridor bits from that gate and all free choices from g. This regenerates the desired transitive gate in one round, independently of the other gates. Moreover, each directed triangle can be generated as majority of its three transitive neighbors. Both triple blocks can generate a cyclic orientation simultaneously, using three original orders that pair the neighbors across blocks, and one fixes the tail bit. Thus the full cyclic completion also appears in the first round. No additional orientations can appear by the already proved closure of the full 70/140 set.

If no gate survives, the two corridor bits are equal, after choosing the orientation of each coordinate so that the boundaries are (0,0) and (1,1). Equality is preserved by majority and prevents asymmetric middle words. The large block fills to Q6 and the small square remains unchanged. The blocks are separately majority-closed; with two inputs on either side, the third input projects onto that side's boundary edge without changing their majority, as in Hadamard's gluing argument. There is no Hamming-one edge across the blocks, since both corridor bits would need to change. This supplies the exact obstruction, not just a residual vertex count.

This connects the peer [gated-bridge metric](https://github.com/eliottcassidy2000/abstract-structures/blob/81b6fc33b3ff4a9b5df67df4a5f86e23c9a68b6f/abstract-concepts/elliptic-gold32-gated-bridge-metric-and-symmetry.md), [partial-cube witness](https://github.com/eliottcassidy2000/math/blob/a69fe38e9f0fb5b7c89cb21be26d5a232c1b9c1c/research/euler-gold32-bridge-register-partial-cube-not-median.md) and [alternative closure comparison](https://github.com/eliottcassidy2000/math/blob/eda028f433d17d6767085170a10043a06cda4af1/research/shannon-gold32-median-convex-tournament-closures.md). Reconstruction from known whole orders is a different operation from routing inside the surviving register; it does not refund actual adjacent swaps. Neither operation has established a relation to rational elliptic rank.

Replay: in Hadamard's pinned block, keep definitions from `const core` through `const count`. Replace the rest of the IIFE body by:
```js
const stat=[];
function immediate(a){const B=new Set(a);for(let i=0;i<a.length;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++)B.add(med(a[i],a[j],a[k]));return [...B];}
for(const tail of [1,2]){
 const lift=(v)=>v.flatMap(x=>Array.from({length:tail},(_,b)=>x|(b<<15)));
 const ends=lift([...Ss,...Ll]),g=lift(Bb),profile={};
 for(let mask=0;mask<(1<<g.length);mask++){
  const seed=[...ends,...g.filter((_,i)=>mask>>i&1)];
  const r=immediate(seed),t=cl(seed);if(r.length!==t.length)throw Error('multiple rounds');
  const count=g.filter(x=>r.includes(x)).length;
  const S=new Set(r),seen=new Set();let comps=[];for(const x of S)if(!seen.has(x)){const a=[x];seen.add(x);for(const v of a)for(let b=0;b<16;b++){const u=v^(1<<b);if(S.has(u)&&!seen.has(u)){seen.add(u);a.push(u);}}comps.push(a.length);}
  let z=[t.length,count,comps.sort((a,b)=>a-b)].join('/');profile[z]=(profile[z]??0)+1;
 }
 stat.push(profile);
}return stat;
```
The mask loop checks all four core and all sixteen tailed registers, including the empty mask.
