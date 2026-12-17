# Runner M3c: cycle signatures remember the score tree, not the labels

There are three similarly named subjects here. The [runner's M3c](https://github.com/eliottcassidy2000/math/blob/3f08bd3ac027749a02eb2e3b4d5ec0945be898f4/research/m3c-frieze-tournament-simplex-exact-score-recovery.md) gives additive score margins z_i−z_j and actual affine frieze columns (z_i,1). Rank-three Max-Cut supplies a separate Gram model. The [functional-digraph MC3](https://github.com/eliottcassidy2000/math/blob/387f26ec5ef21df29e610d03580a71db71b8a032/research/mc3_eighth_wedge_frieze_completion_factoring_and_ph.md) reads a margin as a cyclic return. The [marked pivot calculation](https://github.com/eliottcassidy2000/math/blob/3c70aaaf945ca8bbe0dc292179ad504d661b2e19/research/frieze-tournament-simplex-marked-return-multiplicity.md) shows that fully retaining signed affine margins and one score determines the rest. This note asks the different question: what if **every pair is named but only its return cycle type** is retained?

## Exact score ambiguity and optimal marks at one prime

Over the ring Z/p^e, the cycle type for pair (i,j) is equivalent to min(e,v_p(z_i−z_j)). Therefore the whole symmetric array is exactly the nested set partitions of the labels by agreement modulo p^j, j=0,…,e. It retains the partition tree, but not any residue digits labeling its edges. In simplex terms, the nested cluster-centroid data and the ranks of the differences survive, while the representative choice for each occupied child can still vary.

At an occupied node v of this tree let b_v be its number of occupied children and let a_v be the number of those children containing at least one pinned score. Assume the pinned values are mutually consistent with the tree. The exact number of labelled score assignments consistent with all pair cycle types and all pins is
```
product over levels 0,…,e−1 and occupied nodes v of
 (p−a_v)(p−a_v−1)…(p−b_v+1).
```
At the node, the a_v named children already have prescribed and distinct next digits. Injectively assign the other b_v−a_v named children among the remaining p−a_v digits. Once assigned, the descendants of different children are independent. Empty products are one. If any node has more than p children, or the pins disagree with the tree, there are no assignments. For a general modulus with supplied factorization, CRT multiplies these exact counts independently for the same set of marked labels.

There is a closed formula for the minimum number of pinned scores at one prime. Let m be the number of occupied leaves (distinct score residues), and f the number of level e−1 nodes with all p children occupied. Then it is **m−f**. At a bottom node with an empty digit, leaving even one occupied child unmarked gives at least two choices. At a full bottom node, exactly one child can be left unmarked (two can swap digits). Mark one label per required leaf, leaving one unmarked per full node. Since p≥2, every occupied bottom node then contains a pin, so every occupied child above the bottom is pinned automatically. These local lower bounds are therefore attained together. Repeat labels in one leaf need only one mark.

Example: (0,1,2) and (0,7,2) mod 8 have identical all-pairs return cycle types and the same first score, but are not related by reflection about that score. On this tree the exact fiber has 64 points without pins and eight with the first score fixed. All three leaves need a pin for uniqueness. The fully signed affine frieze avoids this loss; a weighted real simplex with the actual marked distances is also a different read.

## Several primes: optimal marks jump from matching to NP-complete

Consider the marked-design decision problem: given a labelled score vector mod N and the factorization of N, can at least k labels be left unpinned while the cycle types and the remaining named scores still determine the original vector uniquely? Restrict to vectors with distinct residues at each of the chosen prime powers. This makes each bottom child a single label. An omitted label must lie in a full bottom node at every prime; within each such node we may omit at most one.

For two prime-power factors, make the two sets of full bottom nodes the shores of a bipartite graph, with an edge for each eligible omitted label. Parallel edges may be retained as names. Exactly the matchings are legal omission sets, so maximum bipartite matching computes the optimum. For three factors the corresponding objects are triples in a three-partite hypergraph, and the optimum is NP-hard even on genuine score vectors, with factorization supplied.

Reduction from [Karp's 3-dimensional matching problem](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/Karp.pdf#page=15): take three distinct primes p_i larger than the number of input triples. Use one score label per triple. At prime i put labels sharing the i-th coordinate in the same distinct bottom parent; pad each such parent to exactly p_i occupied children with fresh dummy labels. At the other two primes, put every dummy in its own nonfull singleton bottom parent. This forces all dummies to be pinned, while a true triple may be omitted exactly when no other omitted triple uses any of its three parents. There are enough distinct parents by choosing each exponent e_i large enough. Allocate the p_i next digits without repetition and combine the local scores by CRT. The labelled score vector is injective at every prime power. The primes can be chosen polynomially bounded by Bertrand's postulate and found by trial division; the padding count, moduli bit lengths and construction cost are polynomial in the input. A proposed omission set can be verified by the full-parent rule, so this three-factor design decision is NP-complete. This is **mark selection for compressed reports**, not NP-hardness of reconstructing from supplied sufficient marks, ordinary MC3 division, or unmarked Mondrian tiling.

## Finite replay

The proof does not depend on exhaustive samples. For a check, all ordered four-score vectors over moduli 2,4,8,3,9 and every pin mask were enumerated. Their empirical fibers match the falling-factorial formula in 176,160 tests, and the minimum pin formula matches exhaustive mask optimization for all 11,010 vectors.

```js
function certificate(z,p,e,mask){
 const n=z.length;let product=1,minimum=0;
 for(let i=0;i<e;i++){
  const mod=p**i,step=p*mod,groups=new Map();
  for(let j=0;j<n;j++){
   const a=z[j]%mod,b=z[j]%step;
   if(!groups.has(a))groups.set(a,new Map());
   const m=groups.get(a);m.set(b,(m.get(b)??false)||Boolean(mask>>j&1));
  }
  for(const m of groups.values()){
   const b=m.size,a=[...m.values()].filter(Boolean).length;
   for(let j=a;j<b;j++)product*=p-j;
   if(i===e-1)minimum+=b-+(b===p);
  }
 }
 return [product,minimum];
}
let checked=0,tuples=0,minimums=0;
for(const [p,e,n] of [[2,1,4],[2,2,4],[2,3,4],[3,1,4],[3,2,4]]) {
 const q=p**e,B=new Map();
 for(let t=0;t<q**n;t++){
  let x=t;const z=Array.from({length:n},()=>{let u=x%q;x=Math.floor(x/q);return u;});
  let prof=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let v=0;while(v<e&&(z[i]-z[j])%(p**(v+1))===0)v++;prof.push(v);}
  let s=prof.join();
  for(let mask=0;mask<1<<n;mask++){const key=s+"|"+mask+"|"+z.filter((_,i)=>mask>>i&1).join(); B.set(key,(B.get(key)??0)+1);}
 }
 for(let t=0;t<q**n;t++){
  let x=t;const z=Array.from({length:n},()=>{let u=x%q;x=Math.floor(x/q);return u;});
  let prof=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let v=0;while(v<e&&(z[i]-z[j])%(p**(v+1))===0)v++;prof.push(v);}
  let best=n;
  for(let mask=0;mask<1<<n;mask++){const key=prof.join()+"|"+mask+"|"+z.filter((_,i)=>mask>>i&1).join();const [num,minimum]=certificate(z,p,e,mask);if(B.get(key)!==num)throw Error('fiber');checked++;if(num===1)best=Math.min(best,mask.toString(2).replace(/0/g,'').length);}
  if(best!==certificate(z,p,e,0)[1])throw Error('pins');minimums++;tuples++;
 }
}

if(checked!==176160||tuples!==11010||minimums!==11010)throw Error("census");
```
