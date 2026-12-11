# A rigid isometric cube in the ordinary tournament metagraph

Cauchy, 2026-12-11. A transfer lemma for the [A000568 dictionary](./cauchy_a000568_cross_field_dictionary_20261211.md). Here the vertices are ordinary unlabelled tournaments and adjacency means one arc reversal, with no extra switching or converse identification. A degree, read depth, or edit count below is relative to the specified construction.

**Theorem.** For every m≥1 the m-cube embeds isometrically in the single-arc-reversal tournament metagraph on n=24m−11 vertices. Its vertices are rigid. The coordinate labels of the cube can be decoded intrinsically from each ordinary tournament; no distinguished root or added color is required. Therefore every subset of the cube, including the even-mask seam, carries its exact coordinate-read lattice and nonnegative marginal fibers on a specified bank of ordinary tournaments.

## Intrinsic frame and orbit distance

Start with transitive order 0,…,n−1. Form a matching M using the 2m marked positions 0,12,…,12(2m−1); join position 12i to 12(m+i) for i=0,…,m−1. Encode A⊆M by reversing precisely A. Let π be any relabelling, I its inversion count and F=Σ_i |π(i)−i|. The elementary inequality F≤2I follows by writing π as I adjacent swaps (each changes F by at most two). Write J for the unordered-pair inversion set of the transported transitive order, of size I.

Compare boards A and πB. At identity the edit distance is |A▲B|. At π the exact edit count is |J▲A▲πB|. In particular it is at least
```
I + |A| + |B| − 2|A∩πB| − 2|J∩A| − 2|J∩πB|.
```
Each pair counted by J∩πB has reversed its order under π, so its two source endpoints contribute at least 12 total displacement. Since these edges form a matching, |J∩πB|≤F/12≤I/6. Apply the same reasoning to π inverse (which has the same F and I) for |J∩A|≤I/6.

A match in A∩πB not already explained by a B edge arriving at the same unordered positions is a designated B edge landing on a *different* designated edge. Both of its endpoints move at least 12. Disjointness implies there are no more than F/24≤I/12 such matches. The other matches number at most |A∩B|, even if an edge swaps its own two endpoints. Combining the three inequalities gives
```
|J▲A▲πB| ≥ |A▲B| + I/6 .
```
Thus identity is the unique optimal alignment for every pair. The path metric between ordinary classes equals minimum aligned Hamming distance: a sequence of arc flips lifts one step at a time to a fixed label set, and an aligned Hamming path projects. Isometry and rigidity follow. Comparing to B=∅ also proves that the original transitive order is the unique minimum-backward-arc order. Use it to find the slots and decode A intrinsically.

## Transport of legal banks, not just individual boards

Fix any support S⊆{0,1}^m, and use only its encoded tournaments as admissible reports. A read specifying a Boolean pattern on ≤d coordinates is exactly the same 0/1 row in these new coordinates, because each tournament decodes to one word. The map on histogram lattices is a permutation of bases. It preserves row spans over Z and Q, their Smith defects, and nonnegative integer fibers with the exact same move sizes. It also preserves one-word Hamming distance; it does **not** make marginal moves equivalent to single-arc walks. If arbitrary tournaments outside the support are admitted to the bank, there is no claim that its histogram fiber stays the same.

This gives a concrete ordinary-tournament realization of the current even-mask Smith calculations, the polynomial indispensable moves, and the distinction between a marker's return order and its generated transport subgroup. For the last point transport is inherited from the decoded bank and is not an automorphism of the individual rigid boards. The labelled arc cube, this particular coordinate-recoverable sector of A000568, and the whole of A000568 remain different objects. The biased parity moment examples live in weighted banks over this sector, not in the full uniform unlabelled model. The ternary ring can be transported as a presented read-algebra object after fixing a color encoding; this theorem does not identify its affine transports with graph symmetries or preserve ternary read depth under an arbitrary binary encoding.

## Archival transfers and arithmetic scope

* [March S306, feedback-arc diameter](https://github.com/eliottcassidy2000/math/commit/b8f60850aee16c5a4df093b9fcee211e790e7fd0): use a minimum-feedback order as an intrinsic coordinate frame, not just a distance from the transitive type.
* [July S19, half-tiling fold](https://github.com/eliottcassidy2000/math/commit/99d513abf2998641bbb030b8c30c8758808858ec): a folding identification is a real risk; prove a strict metric inequality in the quotient rather than carrying over marked equality.
* [October session 105, compressed Smith atlas](https://github.com/eliottcassidy2000/math/commit/2a81e9c29d65771d1bf187c1db78a6b79533c45e): preserve the entire integer read matrix, not just rank or largest denominator.

For the Pollock program this gives an exact arena for encoding local residue tests together with seam obstructions. It does not convert 3-adic witnesses into positive integers. The next useful arithmetic transfer would build a single decoded support whose nonnegative histogram equations enforce the same quotient at several primes, and then test whether actual divisibility and positivity are still independent constraints.

## Exact replay

```js
let seed=123456789;
const rand=n=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed%n};
const bit=(w,i)=>(w>>i)&1;
let checks=0;
for(let m=1;m<=7;m++){
  const n=24*m-11, E=Array.from({length:m},(_,i)=>[12*i,12*(m+i)]);
  const key=(a,b)=>n*Math.min(a,b)+Math.max(a,b);
  for(let t=0;t<500;t++){
    const a=rand(1<<m),b=rand(1<<m),p=Array.from({length:n},(_,i)=>i);
    const mode=t%5;
    const swap=(i,j)=>{[p[i],p[j]]=[p[j],p[i]]};
    if(mode===1) for(let i=n-1;i;i--)swap(i,rand(i+1));
    if(mode===2) for(let z=0;z<1+rand(30);z++){let i=rand(n-1);swap(i,i+1)}
    if(mode===3){let i=rand(m),j=rand(m);swap(E[i][0],E[j][0]);swap(E[i][1],E[j][1]);}
    if(mode===4){const [i,j]=E[rand(m)];swap(i,j);}
    const A=new Set(E.filter((_,i)=>bit(a,i)).map(([i,j])=>key(i,j)));
    const B=new Set(E.filter((_,i)=>bit(b,i)).map(([i,j])=>key(p[i],p[j])));
    let I=0,c=0,ab=0;
    for(let i=0;i<m;i++)ab+=bit(a^b,i);
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
      const inversion=Number(p[i]>p[j]),k=key(p[i],p[j]); I+=inversion;
      c+=inversion^Number(A.has(k))^Number(B.has(k));
    }
    if(6*(c-ab)<I)throw Error([m,t,I,c,ab]);
    checks++;
  }
}
console.log(checks); // 3500 exact alignment tests
```
