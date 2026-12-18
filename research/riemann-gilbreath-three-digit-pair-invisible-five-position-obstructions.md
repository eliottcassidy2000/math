# Five positions can obstruct two hub words without a single disjoint pair

The [ten-return phase analysis](https://github.com/eliottcassidy2000/math/blob/6fb3cd89cb67e75cf60018dd8ec7d4e03bf4ecd7/research/gilbreath-ten-return-two-type-obstruction-phase-triangles-and-pentagon.md) gives a triangle or pentagon in a graph of actual disjoint lists. There is a separate, sharp obstruction beyond that graph: **all pairs of positions can share a word, yet five positions can require three words**. It is possible using exactly the three ternary choice blocks of the 108-word hub, with its two binary blocks unrestricted. This is a theorem about Cartesian menus; the examples are not claimed to occur as a simultaneous prime-phase box in the named hub.

Let an address a in {0,1,2}^d stand for the box of all words that differ from a in every coordinate; each coordinate allows exactly two digits. Any two boxes intersect, since two two-element lists in a three-element alphabet intersect. Using two physical words to serve all boxes means partitioning the boxes into two groups with nonempty common intersection. A common intersection fails exactly when some coordinate takes all three forbidden values among the chosen addresses. Equivalently, color a 3-uniform hypergraph with two colors, where its edges are triples that are rainbow in at least one coordinate. This explains why an odd-cycle check on the disjoint-pair graph cannot see the obstruction at all.

## Exact thresholds and types

- One ternary block cannot obstruct two words: choose any two distinct digits.
- With two ternary blocks the first obstruction requires **seven** addresses. Two words with different first and second coordinates cover all forbidden addresses except the two opposite corners of their crossed rectangle. Two words with the same first coordinate and distinct second coordinates cover the complement of their common row (and dually for columns). Thus a missing-address set with three or more cells allows a cover: either it contains two cells differing in both coordinates, or all its cells lie in one row or column. Seven addresses fail exactly when the two missing cells share a row or column. There are 18 such labelled seven-sets.
- With three ternary blocks the first obstruction needs **five** addresses. Four cannot fail (partition into two pairs). Five fail iff *every* triple is rainbow in some coordinate: otherwise that triple has a shared word and the remaining pair has another. In the 27-address cube there are **378** such five-sets. Up to coordinate permutation and independent digit relabeling there are exactly two types:
```
000,100,210,221,222   orbit size 162
000,110,201,121,212   orbit size 216
```
Each of the two lists can be checked directly by testing its ten triples. Removing any address restores the two-word cover. Thus this is another literal 3-to-5 transition, but the five-position obstruction here is a hypergraph, not a pentagon in disguise: the pair-disjointness graph is empty.

## Exact replay for the 378 count

```js
const V=Array.from({length:27},(_,x)=>[x%3,(x/3|0)%3,(x/9|0)]);
const P=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const keep=new Set;
function go(A,i){
 if(A.length<5){for(let j=i;j<=27-(5-A.length);j++)go(A.concat(j),j+1);return;}
 for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)for(let c=b+1;c<5;c++)
  if(![0,1,2].some(k=>new Set([V[A[a]][k],V[A[b]][k],V[A[c]][k]]).size===3))return;
 keep.add(A.join(','));
}
go([],0);
if(keep.size!==378)throw Error('count');
const sizes=[];
while(keep.size){
 const A=keep.values().next().value.split(',').map(Number),orb=new Set;
 for(const p of P)for(const x of P)for(const y of P)for(const z of P){
  const w=A.map(j=>x[V[j][p[0]]]+3*y[V[j][p[1]]]+9*z[V[j][p[2]]]).sort((a,b)=>a-b).join(',');
  if(!orb.has(w)&&!keep.delete(w))throw Error('orbit not contained');
  orb.add(w);
 }
 sizes.push(orb.size);
}
if(sizes.sort((a,b)=>a-b).join()!=='162,216')throw Error('orbits');
```

The [marked large-prime rank-three atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-hub-marked-large-prime-obstruction-rank.md) gives the local three-list failure, but two physical words add a coloring step. The [three/four window nerve](https://github.com/eliottcassidy2000/math/blob/800f757aad6868ac2793ae6059845d299da30f51/research/hardy-gilbreath-hub-window-nerve-three-and-four-obstructions.md) is a different object (windows rather than lists); the shared warning is that pairwise agreement can lose higher-order incidence. No claim is made about actual prime runs or the prime-2 boundary.
