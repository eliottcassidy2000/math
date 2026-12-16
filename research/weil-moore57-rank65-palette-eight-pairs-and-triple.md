# Double-Gewirtz Moore edges have reshuffle rank at least 66 over every field

**Conditional on a degree-57 Moore edge with two Gewirtz marks and assumed reshuffle rank 65 over any field.** The structure forces a contradiction with the marked overlap, extending the earlier exclusion in characteristic zero or at least five to characteristics two and three. This does not settle unrestricted Moore-57 existence.

The [persistent-color bound](https://github.com/eliottcassidy2000/math/blob/57b0fc937f2fa1e63d0d68e87205bf48c355acc1/research/moore57-double-gewirtz-persistent-colors-at-most-36.md) and the [partition rank inequality](https://github.com/eliottcassidy2000/math/blob/c7aa0630c9572de7efd4d3b9c6abecc523446d7e/research/moore57-double-gewirtz-persistent-palette-rank-at-least-63.md) force exactly 36 persistent colors. The other 19 colors cannot mix arbitrarily. There are eight disjoint fixed supports of size 112 (each uses two matchings in every star), and one fixed support of size 168 (three matchings in every star). Each of the eight pair supports permits exactly two unordered decompositions into two matchings. Reversal fixes the triple support. Its aligned row and column projections are simple cubic graphs on the two 56-slot sets; the corresponding edges in the Moore grid give a cubic spanning subgraph.

## Defect one in the partition inequality

Let the common part size be m=56. Start from any row palette, and adjoin all other palettes one by one. Count only original parts split **for the first time**. In Hardy's bipartite overlap graph at a step, write a for the number of these original parts in a component and b for the new parts they touch. That component contributes rank b−1 after restricting to the newly split parts and quotienting by functions constant on each original part. We have b≥a, and b≥2 when a=1. Thus `2(b−1)−a≥0`. The actual rank increment is at least the exact quotient-image rank. Since 19 original parts split and the total rank increment is 10, the total slack is exactly one. Therefore the actual rank increases always equal those seen in this quotient, and all components have (a,b)=(2,2), except for just one component of type (3,3) or (1,2). This also says that any incoming part with zero quotient image already lies in the old span. In an (a,a) component the new parts are completely contained in the original union, by the size equality.

## Why two-part supports stay separate

A regular (2,2) step gives a support with two old parts and two new parts. All four intersections are nonempty, and the span of the four indicators has dimension three. Every vector is constant on each of these four atoms and has additive entries on the 2×2 array. An incoming part is not an arbitrary Boolean vector: it is a permutation support and can use at most one directed pair at each input slot. At each slot, the two disjoint matching edges on this support belong either to the two diagonal atoms (if the second decomposition agrees there) or to the two antidiagonal atoms (if it swaps there). Both patterns occur since all four atoms are nonempty. Thus a restriction of an incoming part cannot select both atoms on either diagonal. Additivity equates the two diagonal sums in the field; since each is now 0 or 1, their integer values agree in **every** characteristic. Therefore the restriction is empty or selects one atom from each diagonal, hence is exactly one of the four old or alternate parts and has weight m. No minimum-weight assertion about arbitrary Boolean vectors or about the triple is needed.

Induct on steps. Apart from the new parts touching newly split original parts, all incoming parts have zero quotient image. On an existing two-part support their restrictions therefore lie in the old three-dimensional span. If an incoming part meets the support, it must use a full m points there and cannot meet another support. Each regular or (3,3) overlap component is self-contained by size, so neither can damage an older two-part support. Intact original parts are also self-contained.

The only leak is (1,2): two incoming parts fill the newly split original part and use precisely m further points. At that stage there is no triple yet. Other incoming parts each occupy a full part's worth of a previous two-part support, or an intact original part. Thus each old two-part support loses an integer multiple of m points to the leak. The two leaking parts must draw from exactly one older support, and form a triple with that support and the newly split original part. Their union remains isolated during future regular steps: parts with quotient image are self-contained, whereas parts with zero quotient image cannot mix the triple with intact original parts or older two-part supports by the same minimum-weight argument. The triple span has dimension five, either from 3+2 in the direct (3,3) case or 3+1+1 in the leaking case. All surviving two-part spans remain dimension three; their two decompositions were both used when they were first formed. Consequently 19=8·2+3 is the final support pattern.

In characteristic two the checkerboards really do belong to the ambient Boolean span and can have weight below m, but they use two edges at the same input slot whenever present. They cannot be restrictions of a matching. The exceptional-step argument uses restrictions of the other individual incoming parts, not the possibly nonmatching union of the two leaking parts; counting the remaining full-size parts therefore works in characteristic two as well.

## Keep the triple's row and column labels

The support components just described are intrinsic: join two ordered column pairs when they occur in a common matching vector, then take connected components. Each pair support is connected since the old and alternate partitions overlap. The same holds for the triple; otherwise some original part would be an isolated persistent part, since a disconnected union of only three original parts has a singleton component. Reversing every ordered column pair maps matching vectors to matching vectors (the inverse appears on the reversed ordered row pair), so it permutes the support components. In particular it fixes the unique triple.

The triple support is now a symmetric set of directed column pairs, with exactly three outgoing pairs at every column because it is a union of three permutation supports. It is therefore the arc set of a simple cubic graph. Similarly the set of ordered row pairs whose matching lies on that triple is symmetric and has three outgoing pairs at each row. Keeping only those row-pair strips gives every grid cell exactly three neighbors. Both marked projections are cubic graphs, but this does not assert that their product admits any valid assignment of the three matchings or embeds into a complete Moore edge grid.

## Close the last two characteristics

[Hardy's independent packet argument](https://github.com/eliottcassidy2000/math/blob/0a464b15993b7515fa103381b9265a26fce201e7/research/moore57-double-gewirtz-rank-65-packet-overlap-obstruction.md) already closes characteristic zero and at least five. Its final count is integral and works unchanged once the supports are known in small characteristic. In a k-color packet, let p and q count the displacement units above 8 (one per additional six) in the column and row pencils. Both are constant across pencils: on each side they sum a fixed marked set of directed pairs, as the packet support is fixed. Each ordered marked row pair in the packet gives at most p units, and there are exactly 8k+6q such row pairs. The nonpersistent packets have k≤3, and the persistent colors spend 18 on both sides, leaving sum p=sum q=2. Thus the residual marked units are at most sum p(8k+6q)≤72. But overlap 2900 and the 36 persistent contributions require exactly (5800−4480)/6−18·8=76. This contradiction proves **rank at least 66 over every field** under the double-Gewirtz assumption.

### Tiny replay of the matching-constrained Boolean step

```js

// 0/1 part of a span of two two-color partitions.
// Each input takes both atoms of one diagonal, so block row maxima are 1.
for(const modulus of [2,3,5,7]){
 const feasible=[];
 for(let mask=0;mask<16;mask++){
  const [a,b,c,d]=Array.from({length:4},(_,i)=>(mask>>i)&1);
  if((a+d-b-c)%modulus===0 && a+d<=1 && b+c<=1)feasible.push(mask);
 }
 if(feasible.join()!=="0,3,5,10,12")throw Error(modulus);
}
```
