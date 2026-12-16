# The fixed punctured-carry tariff follows from twelve tight cube edges

The [adaptive cube theorem](https://github.com/eliottcassidy2000/math/blob/5ee4d81e2f172cf0b643bcf3fd85c0cd9334d133/research/moore57-punctured-carry-all-error-adaptive-strategy.md) allows repeated logical queries. In the same repeatable model, fixed carries need exactly 5 queries for distance 1, exactly 3d at even distance d, and exactly 3d+1 at odd distance d≥3. This recovers the tariff in the [physical-position result](https://github.com/eliottcassidy2000/math/blob/27f1f81315bc73e1c0644f1939b26b3b1f47cf68/research/moore57-full-latin-distinct-carry-noise-tariff-through-thirty-two.md) by a direct tight-equation proof and extends it to unrestricted multiplicity. It gives a short certificate for the fixed-bank parity surcharge, independently of any physical-position capacity.

Let w_ij be the multiplicity of edge ij in K(4,4) minus the matching i=j. The row and column degrees are a_i and b_j, and total multiplicity is M. When the possible hidden vertices are adjacent in the cube, their answer words differ at a_i+b_j−2w_ij positions. Sum these distances over all twelve cube edges. Each degree appears three times and each edge multiplicity is subtracted twice, giving 4M≥12d.

If M=3d, all twelve edge constraints are equalities. For each i, sum 2w_ij=a_i+b_j−d over j≠i, obtaining 2a_i=3a_i+M−b_i−3d, hence a_i=b_i. Thus a_i+a_j≡d mod 2 for all unequal i,j, impossible for odd d by taking any triangle on the four index names. This triangle is on the quotient index set; the query graph itself is bipartite.

For even d use every cube edge d/2 times. Adjacent vertices have distance d and nonadjacent vertices have distance 3d/2. For d=3 use the ten-read list of multiplicities below in lexicographic edge order, then concatenate the even bank for any higher odd distance. At d=1, each query adds exactly two ones across the eight response words. Eight distinct words of length four have at least ten ones in total (one weight zero, at most four weight one). Five suffice by the displayed bank.

```js
const E=[];
for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i!==j)E.push([i,j+4]);
for(const [d,w] of [[1,[0,0,0,0,0,1,0,0,1,1,1,1]],[3,[0,0,1,0,1,2,1,1,1,1,1,1]]]) {
 let min=Infinity;
 for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)
  min=Math.min(min,E.reduce((s,[a,b],k)=>s+w[k]*Number((i===a||i===b)!==(j===a||j===b)),0));
 if(min!==d)throw Error([d,min]);
}
```

This result concerns wrong reported carries or erasures, not edits to a Moore graph or existence of the underlying local carrier.
