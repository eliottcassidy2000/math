# The three weighted stride tests have a joint tetrahedral range

In [Nemenyi's stride-three construction](https://github.com/eliottcassidy2000/math/blob/c940dea90a1d865f17b8b82907c47cf2f8a87dba/research/nemenyi-gilbreath-stride-three-weighted-potential-sharp.md), the two-bit potential can follow any prescribed trajectory on an arbitrary odd-residue tape. This sharpens its scalar extrema to simultaneous readout. The statements about realizability are for arbitrary tapes, **not** for consecutive primes.

Take geometric weights w_j=w_0 q^j, with 0<q<1. Summation by parts sends the three weighted sums, in units w_0, to

    v(initial) − Σ_(j≥0) (1−q)q^j v(future_j),   v(X,Y)=(X,Y,XY).

The four v's are the vertices of a tetrahedron. In barycentric coordinates the averaged term is an ordinary four-state probability vector: the j-th geometric atom is assigned to one state. The associated compact set S_q satisfies S_q=union_i[(1−q)e_i+q S_q]. Coordinate changes between probabilities and the three Walsh characters are invertible on the simplex.

## Full support thresholds test the 3-to-4 transition

For a D-state freely chosen potential with independent vertex labels in the geometric sum, the simplex is filled iff q≥1−1/D. Necessity: for smaller q the first atom is larger than 1/D, so the barycenter is impossible. Sufficiency: every target vector has a component ≥1/D≥1−q. Greedily assign the first atom there, rescale the remainder by q, and repeat; the error tends to zero.

For the stride-three potential this means the joint tetrahedron fills exactly at q=3/4. A single character fills its interval at q=1/2. The pair (X,Y) fills its square at q=1/2 as well, by assigning the two binary coordinates independently at each time. The scalar sum X+Y has three equally spaced values and fills its interval iff q≥1/3: the three interval images have translations 0,(1−q)/2,1−q after rescaling to [0,1], and cover that interval iff they overlap or touch. Thus even fully filled lower-dimensional readouts need not mean that the joint range is filled. For three abstract basis states the full-simplex threshold would instead be q=2/3.

## Exact distance from complete joint balance

Measure distance to the uniform four-state vector in probability total variation (not Euclidean distance of the three Walsh coordinates). Then

    dist_TV(uniform, S_q) = max(0, 3/4−q).

For q<3/4 the first atom forces that excess over 1/4 in its chosen bin. To attain the bound, leave that atom alone and put every subsequent atom in the other three bins, none above capacity 1/4. Before atom j≥1, the remaining combined capacity of those bins is 3/4−q+q^j. It is at least 3(1−q)q^j, three times the current atom. For q≥2/3 this is immediate; otherwise the worst case is j=1, and the difference is exactly 3(q−1/2)^2. At least one bin can therefore accept the atom, indefinitely. Only the first bin lies above 1/4, proving equality. The four-state cancellation is special: with five states at q=1/2, each of the first two atoms exceeds 1/5, and putting them in the same bin or different bins both force more excess than the first atom alone.

If the **full entrance state** is fixed, [Cauchy's marked entrance rule](https://github.com/eliottcassidy2000/math/blob/03a9c944b4fdc978edae182ab177d0b0dc8c6179/research/cauchy-gilbreath-stride-three-weighted-tails.md) restricts only the first future pair to one edge (two states). The exact averaging range is then the union of the two corresponding translates (1−q)e_i+q S_q. The same optimal balance distance holds, since the first bin in the greedy proof can be chosen from that edge. Even at q≥3/4 this union is not its whole convex hull: split the first mass (1−q) equally over the two allowed coordinates and put the remaining q in the other coordinates. This point belongs to the convex hull but cannot receive the forced first atom.

This parallels the [visible rotation flow polytope](https://github.com/eliottcassidy2000/abstract-structures/blob/d8e9d85039c1a6f4354bc2a7727f0fab03dd82e0/abstract-concepts/gilbreath-terminal-bank-flow-polytope.md), where joint allowed outcomes also cannot be inferred from the marginal ranges. The [weighted cross-phase rule](https://github.com/eliottcassidy2000/abstract-structures/blob/2e26feb25e36fcd5d66aaca3a6afdfc98cc7ca2a/abstract-concepts/shannon-gilbreath-weighted-cross-phase-conservation.md) supplies the common weights. [The gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) provides the separate analogy of individually feasible cuts that do not fill their joint range.

## Integer replay of the three-bin allocation

```js
let checks=0;
for(let a=1n;a<400n;a++) {
  const b=400n;
  if(4n*a>=3n*b) continue;
  // Use one common denominator b^80 for the first 80 atoms.
  const base=b**80n, rem=[base/4n,base/4n,base/4n];
  for(let j=1n;j<80n;j++){
    const w=(b-a)*a**j*b**(79n-j);
    const i=rem.findIndex(x=>x>=w);if(i<0)throw Error("capacity");
    rem[i]-=w;checks++;
  }
}
console.log(checks);
```
