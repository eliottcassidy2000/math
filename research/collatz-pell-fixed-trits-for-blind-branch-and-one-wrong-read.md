# Fixed trits for two Pell relay repairs

Two different Pell-reader problems admit three-symbol answers, and neither admits a binary answer in the same fixed format. Both statements are about the actual length-(32,32) square-join families. They do not give a descent proof.

## 1. The individually branch-blind 199/601 readers

Use [Euclid's exact phase matchings](https://github.com/eliottcassidy2000/math/blob/a0da43f3f9654f248487dd25378d7e1cf18b4080/research/collatz-pell-two-blind-raw-boards-199-601-recover-branch.md). Fix the critical 41 phase (one may also fix the central 523/29 blind cell). Denote the actual exponent mod 25 by j. The 199 read pairs even j with odd 3−j. The 601 read pairs even j with odd 15−j. Each pair is realized by the original rung and seed guards. Give the full 199 address to the decoder. The 601 observer is to send a **fixed function of its own raw address only**, without seeing 199. The target is the branch and j; even branch alone requires the same alphabet.

Contract each 601 pair to the vertex named by its even j. The 199 pair from even j ends at the 601 vertex named j+12. Thus the conflict graph is the single cycle of length 25 (12 is a unit mod 25). A valid compressed answer is exactly a proper coloring: the 199 pairs are exactly the ambiguities the decoder must distinguish. The cycle is odd, so the exact alphabet size is three. For an explicit code number the 601 vertex j by i=23j mod 25. Use color i mod 2 for i=0,…,23, and a third color for i=24. The 601 address labels its 601 vertex, not its actual branch, so this really is a function of the raw address alone. A predicate chosen *after* seeing 199 can instead ask for one binary split of its two candidates; that is a different model.

Under uniform j on either branch, the optimal mean cost for a fixed binary prefix code of the compressed reply is **38/25 bits**. Any color class is independent, and the largest independent set has size 12. At most one codeword can have length one unless the whole alphabet contains only two letters. Thus at least 13 of the 25 equally weighted readings cost at least two bits. The displayed coloring has class sizes 12,12,1 and attains the bound with lengths 1,2,2.

The same compression obstruction survives equal or unequal finite prime-power precisions for these two raw boards. Their [exact lift description](https://github.com/eliottcassidy2000/math/blob/a0da43f3f9654f248487dd25378d7e1cf18b4080/research/collatz-pell-two-blind-raw-boards-199-601-recover-branch.md) supplies independent fine digits by CRT on both branches for every coarse address. Hence the new conflict graph replaces each 601 vertex by an independent group and each cycle edge by all cross pairs of the two corresponding groups. It contains a 25-cycle and is colored by the same coarse three-color code.

## 2. One wrong read in the 37643 relay bank

Use [Ramanujan's three distinct reflection centers and fourth unfolded reader](https://github.com/eliottcassidy2000/math/blob/7df176f4857f4969454f44d6d93815b99fd28504/research/ramanujan-collatz-pell-two-reflections-and-37643-relay.md#sharp-ceiling-for-correcting-one-wrong-unshifted-read). Fix the branch and preceding coarse phase, including the old 41 phase. Read the raw addresses mod 225859, 752861, and 2032721 in full. For mod 3162011 the fourth observer sends a fixed compressed symbol of its own address. The three full readers have different reflection centers modulo p=37643 (in the shared exponent coordinate, 30179, 16529, 13093). The three permitted reflections preserve the fixed guard cosets, so every reflected pair of distinct digits can actually agree on that reader; sufficiently large CRT representatives keep both first meetings. The fourth raw address recovers the target digit uniquely once the old 41 phase is fixed.

The minimum fourth alphabet is **three**, correcting one arbitrary wrong symbol (including a wrong compressed reply). Two different digits agree in at most one full reader. If they agree in one, their fourth symbols must differ for distance at least three, while if they agree in none, distance three is already present. Thus proper coloring of the union of the three reflection matchings is the exact requirement, not merely a sufficient construction. Necessity still allows the compressed predicate to use its whole raw address: on this fixed coarse cell the fourth observer has exactly p addresses, one per digit.

Two distinct reflections make a spanning path because their composition is a nonzero translation in F_p. Normalize them to x↦−x and x↦1−x. With p=2h+1 the path is 0,1,−1,2,−2,…,h,−h. Its two color classes must be {1,…,h} and {0,−1,…,−h}. A further reflection can respect this coloring only if it maps the shorter interval into the longer one. A cyclic interval of length h fits into the consecutive interval of length h+1 in exactly two placements; both are already used. Hence any third distinct reflection prevents a two-coloring. For the upper bound root a spanning tree at the fixed vertex of one reflection (degree two). Color in reverse tree-search order, so each nonroot has an uncolored parent and at most two previously colored neighbors; the root also has at most two. This gives a constructive three-coloring using no sign or branch read.

In contrast to [the adaptive expensive-read count](https://github.com/eliottcassidy2000/math/blob/07a3a05993a2ef7ba088196505cf877a1e20f300/research/collatz-pell-37643-complementary-folds-cheap-two-prime-relay.md), this theorem prices the **alphabet** of the final fixed reply, not the number of physical reads or the largest relay prime. The graph also gives a finite transfer to the [Gilbreath odd-cycle read obstruction](https://github.com/eliottcassidy2000/math/blob/9ecdf63560dc0aaad1cbb5dfb10e6d751bbdb01e/research/gilbreath-conflict-graph-odd-cycle-parity-and-projective-spread.md): three symbols are needed to distinguish actual ambiguity pairs, not to bound prime-gap heights.

## Exact graph replay

```js
const assert=x=>{if(!x)throw Error("check");};
const mod=(x,p)=>(x%p+p)%p;
for(let j=0;j<25;j++){
 const t=x=>{const v=mod(23*x,25);return v===24?2:v%2;};
 assert(t(j)!==t(mod(j+12,25)));
}
const p=37643,C=[30179,16529,13093],root=mod(C[0]*(p+1)/2,p);
const neighbors=x=>C.map(c=>mod(c-x,p)).filter(y=>x!==y);
const seen=new Uint8Array(p),queue=[root];
seen[root]=1;
for(let i=0;i<queue.length;i++)for(const y of neighbors(queue[i])){
 if(!seen[y]){seen[y]=1;queue.push(y);}
}
assert(queue.length===p&&neighbors(root).length===2);
const colors=new Int8Array(p).fill(-1);
for(const x of queue.reverse()){
 const used=new Set(neighbors(x).map(y=>colors[y]));
 colors[x]=[0,1,2].find(c=>!used.has(c));
}
assert(new Set(colors).size===3);
for(let x=0;x<p;x++)for(const y of neighbors(x))assert(colors[x]!==colors[y]);
```
