# One wrong circular-order triangle: exact small banks and a projective family

The [affine-five-cycle bank](https://github.com/eliottcassidy2000/math/blob/e1c096b9f5352a4f7144f74e9373304393ed43ba/research/carousel-fixed-triangle-banks-affine-five-cycle-packings.md) uses line intersections to save clean reads. The [full-bank distance](https://github.com/eliottcassidy2000/abstract-structures/blob/7ca5b5873b8d00e551552273d6c67e1a6b516708/concepts/coherence-vs-cost/circular-order-triangle-code-distance-and-first-unanchored-banks.md) allows faults but uses every triple. Combining the physical triple model with a different local block gives exact one-fault optima at small orders and quadratic-size noisy banks on an infinite family.

## Exact minimums

A report is the cyclic orientation of one named triple, with no physical triple reported twice. For **one arbitrary wrong answer** the bank must have distance at least three over the binary words of circular orders. Swapping any two adjacent names changes exactly the triples containing that pair. Thus every named pair must be contained in at least three queried triples. The lower bound is binom(n,2), since a queried triple contains three pairs.

- At five names the full ten reads attain that lower bound.
- At six names the lower bound improves to sixteen. A fifteen-read bank would cover each pair exactly three times; the five pairs at one vertex would then demand fifteen incidences, impossible because each triple containing that vertex supplies two. Sixteen are attained by omitting **012, 034, 135, 245** from the full six-name list.
- At seven names the general bound **21** is attained. Label names by Z/7 and use every translate of each of the triples **012, 014, 024**. The three orbits are disjoint and each pair is covered exactly three times. Exact distance three was checked by all pairs of the 720 circular orders (29,743 different nonzero difference words). The replay also verifies the six-name bank. Pair coverage is only a necessary condition in this argument; the claimed distances use the actual order words, not all vectors of a binary linear register.

There is no one-error bank with fewer than five names, even using every triple, because adjacent swaps then change fewer than three reports.

## An infinite construction preserving one-error recovery

Take the non-anchor names to be the points of projective space PG(k,5), k≥1, and add one common external anchor. Every projective line has six points and every pair of points determines exactly one line. On the line together with the anchor, use the 21-read seven-name bank above in any fixed labeling. No physical triple is repeated across lines: two different blocks intersect in at most the anchor and one point.

Two distinct circular orders normalized to start at the anchor disagree on some pair of non-anchor names. Its line's two induced orders are distinct, so at least three *physical reports within that one bank* distinguish them. Thus the entire register corrects one wrong report. With m=(5^(k+1)−1)/4 non-anchor names, the total is
```
21 · binom(m,2)/binom(6,2) = (7/5) binom(m,2).
```
For 32 total names this uses 651 reports, versus 4,960 for the full triple bank and a general lower bound of 496. The construction attains distance at least three, not necessarily the minimum number of global reports. For comparison, the noiseless affine-five-cycle kernel argument prices missing *directions*, while this construction guarantees multiple disjoint named observations at the local witness line. The older [shared-edge fault atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/dual-face-shared-edge-faults.md) is the warning that these two costs are distinct.

## Replay of local banks

```js
const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(t=>[x,...t])):[[]];
for(const n of [5,6,7]){
 const A=Array.from({length:n},(_,i)=>i),T=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)T.push([i,j,k]);
 const cyclic=new Set();
 if(n===7)for(const b of [[0,1,2],[0,1,4],[0,2,4]])for(let i=0;i<7;i++)cyclic.add(b.map(x=>(x+i)%7).sort().join(''));
 const S=T.filter(v=>n===5||(n===6?!['012','034','135','245'].includes(v.join('')):cyclic.has(v.join(''))));
 const W=perm(A.slice(1)).map(a=>{
   const p=[];[0,...a].forEach((x,i)=>p[x]=i);
   return S.reduce((s,[i,j,k],l)=>s|(((p[i]>p[j])^(p[j]>p[k])^(p[i]>p[k]))<<l),0);
 });
 let d=100;
 for(let i=0;i<W.length;i++)for(let j=0;j<i;j++){let z=W[i]^W[j],w=0;while(z){z&=z-1;w++;}d=Math.min(d,w);}
 if(d!==3||S.length!==({5:10,6:16,7:21}[n]))throw Error([n,d,S]);
 console.log(n,S.length,d);
}
```
