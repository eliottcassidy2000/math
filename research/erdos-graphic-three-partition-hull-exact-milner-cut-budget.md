# One rung below the full graphic hull: the exact three-partition budget

**Proved over every field, allowing arbitrary linear coordinates.** For the complete graph on n≥3 vertices, let D_k be the minimum coordinate-hull dimension preserving all named sums of at most k lines F(e_u−e_v) inside W={sum of coordinates =0}. The [base-two bounded-join bound](https://github.com/eliottcassidy2000/abstract-structures/blob/8d6a7af51894b302a262f0c54171defe1d558af5/abstract-concepts/graphic-flag-k-join-hull-sharp-exponential-base.md) is exact at k=n−2, using all unordered nontrivial cuts. The immediately preceding rung is
```
D_(n−3)(K_n;F) = 2^(n−1) − 1 − binom(n−1,ceil(n/2)).
```
For instance K_5 needs 11 coordinates for its two-edge joins and 15 for its three-edge joins. The construction and the lower bound do not depend on the field or tournament orientations. This is a finite ordinary graphic result, not arithmetic gluing.

## Reduce to partitions into three connected parts

For a coordinate functional on W, use labels on vertices modulo adding a constant. For an edge line, the minimal ambient coordinate support is exactly its nonzero coordinates; one may shrink any larger assigned support to this one without losing a preserved join. For an edge family E, write P for its components, including isolated vertices. Its span is the vectors whose sum on each P-block vanishes. A coordinate annihilates that span exactly when its labels are constant on each block.

For connected G there is an equivalence at k=n−3: it suffices to preserve the spans of partitions into **three connected blocks**. Necessity follows by selecting a spanning tree in each block, using exactly n−3 edges. Conversely, take any E using at most n−3 edges. The partition P has c≥3 blocks. Contract them in G and take a spanning tree of the connected quotient. For each quotient tree edge, remove it and one other tree edge, obtaining three connected groups of P-blocks. Each qualifying coordinate from that coarsened partition also annihilates the original edge span. If all such coordinates vanish on x, preservation of the three-block partition forces zero sum on its three groups, hence on either side of the first tree edge. These tree cuts recover every P-block sum, by peeling tree leaves. The same argument with E empty ensures injectivity.

## Three-valued coordinates do not improve the optimum

A useful coordinate for a three-block partition has at most three different vertex labels. A two-valued one is a cut indicator after scaling and adding a constant. A three-valued coordinate is useful only for the *one* three-block partition consisting of its label classes. For any fixed three-block partition, any two different block cuts independently read its two free totals, over every field. If fewer than two block cuts are present, at least the missing number of independent equations must come from coordinates private to that very partition. Replace them by missing block cuts. An added cut can only help other tests; repeats or overcounts can be deleted. Thus an optimal solution exists with cuts only, even if the original hull was allowed arbitrary linear forms.

In particular, for any connected graph there is an exact combinatorial reformulation: form the conflict graph on unordered nontrivial cuts, joining two if they are distinct block cuts of one partition into three connected parts. The optimal hull dimension at this rung is its minimum vertex-cover size. The same optimal cut bank works over all fields.

## The complete graph is an intersecting-antichain problem

For K_n every three-block partition qualifies. Two distinct cuts cannot be omitted together exactly when some two sides of them are disjoint, equivalently when their four crossing regions are *not* all nonempty. Orient each omitted cut by its side not containing a fixed root. The complements' intersection contains the root automatically. The other three crossing conditions say that these rooted sides intersect and neither contains the other. Thus omitted cuts are precisely an intersecting antichain on n−1 letters. [Milner's intersecting-antichain theorem](https://doi.org/10.1112/jlms/s1-43.1.204) gives maximum size binom(n−1,ceil(n/2)); an attaining family is the full layer of that size parameter. Keep all other cuts. The resulting all-field hull needs no extra vertex coordinates. For n=3 the answer is 2, as expected from injectivity alone.

The following exhaustive test checks the attaining cut bank on every three-block partition through n=9. In order n=3 through 9 the hull sizes are 2, 4, 11, 21, 48, 92, 199.

```js
function pop(x){let r=0;while(x){r++;x&=x-1;}return r;}
function choose(n,k){let z=1;for(let i=1;i<=k;i++)z=z*(n-i+1)/i;return z;}
const counts=[];
for(let n=3;n<=9;n++){
 const U=(1<<n)-1,V=U>>1,k=Math.ceil(n/2);
 const omit=A=>pop(A>V?U^A:A)===k;
 for(let A=1;A<U;A++)for(let B=U^A;B;B=(B-1)&(U^A)){
  const C=U^A^B;
  if(C&&[A,B,C].filter(omit).length>1)throw Error('lost partition');
 }
 counts.push(V-choose(n-1,k));
}
if(counts.join()!=='2,4,11,21,48,92,199')throw Error('count');
```
