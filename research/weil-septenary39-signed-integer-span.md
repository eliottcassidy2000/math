# No linear congruence separates the width-39 triple target

The [exact eightfold positive realization](https://github.com/eliottcassidy2000/math/blob/26bfd8e38857d6cc89b2b19ea14c317a09ebc047/research/septenary39-fano-symmetric-integer-lift-exact-eight.md) has a stronger, asymmetric consequence. The unscaled triple target D is an **integer signed sum** of permutation transports. In particular, no linear congruence modulo any integer can exclude it from the span. This does **not** give a nonnegative integer sum or a width-39 bank.

Let A be the 1225×5040 integer matrix whose columns are all permutation transports on the 35 triples of a seven-point set, and L its integer column lattice. The eightfold realization gives 8D∈L. The remaining question is whether the saturation quotient can have 2-torsion.

**Characteristic zero upper bound.** Each transport commutes with the Johnson adjacency on triples (intersection size two). On real vector spaces of j-subsets let R_j be the up-incidence operator and L_{j+1}=R_j^t. Counting add-delete pairs gives L_{j+1}R_j−R_{j−1}L_j=(7−2j)I, so R_j is injective for j<3 by taking inner products. Raising the primitive space ker L_j to level 3 gives dimensions binom(7,j)−binom(7,j−1) for j=0,1,2,3, with the j=0 space interpreted as constants. Iterating the commutator, R_2L_3 acts on these spaces by (3−j)(5−j); subtract 3I to get Johnson adjacency. The four distinct eigenvalues are 12,5,0,−3, with multiplicities 1,6,14,14. Their dimensions sum to 35. Any commuting matrix is block diagonal, so the span has dimension at most 1²+6²+14²+14²=429.

**Exact binary lower bound.** The following replay gives rank 429 over F₂, so the rational rank is also 429. The Smith form has 429 nonzero invariant factors, all odd. Thus the finite saturation quotient of L has odd order. The class of D is defined because 8D∈L, and it is killed by eight, so the class is zero.

This prices a different obstruction from the [signed exit trades](https://github.com/eliottcassidy2000/math/blob/d01473caf5cd65dc0c88d1d7f5d6328900735ea3/research/septenary39-four-exit-trades-and-order-four-cover.md): the lattice alone cannot explain width 39, even though endpoint trade balance is useful once the number of exits and physical capacities are imposed. It is the same distinction as the atlas's [coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md). There is also no separation by any linear inequality on the real nonnegative cone, by the eightfold positive witness. Joint integrality and positivity, possibly enforced by nonlinear or lifted constraints, remain essential.

```js
// Use the marked triple setup through cells(P) of the eightfold lift note.
const B=[];
let rank=0;
for(const P of perms){
 let a=cells(P).reduce((x,i)=>x|(1n<<BigInt(i)),0n);
 while(a){
  const i=a.toString(2).length-1;
  if(B[i]) a^=B[i];
  else {B[i]=a;rank++;break;}
 }
}
if(perms.length!==5040||rank!==429) throw Error("binary rank");
```
