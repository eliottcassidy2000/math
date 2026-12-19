# Partial lifts that preserve their named graded membership slots

The [Hall deficit for partial lifts](https://github.com/eliottcassidy2000/math/blob/526a1b842e6f589a2350bdd1136328d34773a490/research/absolute-shtuka-priority-graded-partial-lifts-hall-deficit.md) permits a projection in a stronger graded membership to fill a weaker labelled quota. That is appropriate for maximizing the rank of a partial list. A different question arises when a partial list must be *extendable to an adapted basis of the graded flags*, even if the extension need not lift upstairs. This stronger requirement has an exact, simpler price, and the two prices can differ by almost the whole grade dimension.

Work over a field. Fix a priority quotient G on which the remaining named flags split together. For an occupied membership tuple α, let F_α be the intersection of its named steps **on G**. Use α<β to mean that β imposes stronger memberships. Define
```
D_α = sum of F_β for β>α,
Q_α = F_α/D_α,
L_α = image on G of the corresponding actual intersection upstairs,
r_α = rank(L_α → Q_α).
```
Here Q_α is the canonical membership atom; its dimension is the usual quota of the type. The map to Q_α differs from measuring the rank of L_α itself.

**Compatible partial-lift formula.** The maximum number of projected actual lifts that can be kept, with their prescribed labels, inside one future adapted graded basis is **Σ r_α**. If an old partial list is already given, the maximum number of its vectors that can be kept is the sum, over α, of the ranks of *its own images* in Q_α. A label-preserving upgrade can keep every old projected vector exactly if those images are independent within each label. This statement permits completing the graded frame with vectors that have no joint lift upstairs; the maximum formula counts only the members that do have such a lift.

## Proof

An adapted graded basis induces a basis of each Q_α on its α-labelled block: every strictly stronger block dies in Q_α, and in a common split decomposition F_α is exactly the sum of the blocks at α and stronger. This proves the upper bound and the necessary condition on old choices.

Conversely, choose actual projected lifts whose images form an independent family in each Q_α. Extend those images to bases of the quotients and choose any representatives in F_α for the additional elements. Order the tuples by a linear extension of increasing strength. In a previously fixed split decomposition of G, the resulting block matrix is triangular with the chosen invertible diagonal blocks. It is a basis. For each named flag step, every basis vector whose label belongs to that step lies in the step, and the number of these vectors equals its dimension, so the basis is adapted. For an old list, select a maximal independent image subset separately in each atom and apply the same construction.

Thus even if the input list was independent in G, a hidden cancellation in one canonical atom can force a replacement. The admissible subsets of a finite old list that extend to a graded adapted basis form a direct sum of linear matroids (one on each label's atom images); no analogous statement is inferred for unconstrained rank-only lift systems.

Over F_q one can also count the possible tagged spans of kept vectors. If h_α is the kernel dimension of L_α→Q_α, then the number of choices of an α-labelled subspace of dimension t_α on which the atom map is injective is
```
GaussianBinomial(r_α,t_α)_q · q^(h_α t_α).
```
Choose its image, then choose a linear section into L_α over that image; sections form an affine space of the displayed size. Multiply over α for the number of tagged plans. This counts projected subspaces, not choices of actual upstairs representatives or different unlabelled sums.

## Largest possible gap between the two objectives

For any n≥2, take upstairs basis e_0,…,e_(n−1),w, and priority kernel K=⟨w⟩. The quotient G has basis x_i=πe_i. Include the binary flag step A=⟨e_0,…,e_(n−1)⟩, and n other binary steps
```
B_i = {sum_(j≥i) c_j e_j + c_i w}.
```
On G the projected A is all of G and the projected B_i are nested tails. Thus x_j belongs to A and to precisely B_0,…,B_j. The eligible projected space for this occupied tuple is
```
L_j = π(A ∩ B_0 ∩ … ∩ B_j) = span(x_(j+1),…,x_(n−1)).
```
Indeed A forces the w-coordinate to be zero and each B_i membership then forces c_i=0. So every atom image is zero and **no** actual projected lift can be kept in its own named slot of an adapted frame. But the loose Hall problem retains **n−1** independent lifts: put x_(j+1) in slot j for 0≤j<n−1; the strongest slot has no lift. The separation n−1 is the largest possible on an n-dimensional grade. If the loose problem ever retained n, its full quota list would be an adapted basis by the same triangular argument, and there would be no difference.

This example uses split quotient flags over every field, including characteristic two. It does not claim an integral, transported, or Frobenius-compatible lift. The [shared-witness archive card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) motivates keeping one compatible completed frame, rather than fitting marks separately; [clock versus address](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) motivates keeping the exact labelled atom rather than its total dimension; [period versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) points to separating the diagonal rank obstruction from an arithmetic transport obstruction.

```js
function verify(n){
 const W=1<<n,F=(i,x)=>!(x&((1<<i)-1));
 const A=x=>!(x&W);
 const B=(i,x)=>F(i,x)&&Boolean(x&W)===Boolean(x&(1<<i));
 const L=[];
 for(let j=0;j<n;j++){
  const S=new Set();
  for(let v=0;v<(W<<1);v++)
   if(A(v)&&Array.from({length:j+1},(_,i)=>i).every(i=>B(i,v)))S.add(v&(W-1));
  const want=new Set(Array.from({length:W>>(j+1)},(_,u)=>u<<(j+1)));
  if(S.size!==want.size||[...S].some(x=>!want.has(x)))throw Error("wrong eligible space");
  if([...S].some(x=>x&(1<<j)))throw Error("borrowed atom");
  L.push(S);
 }
 for(let j=0;j<n-1;j++)if(!L[j].has(1<<(j+1)))throw Error("lost loose lift");
}
for(let n=2;n<=10;n++)verify(n);

```
