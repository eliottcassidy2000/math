# Arbitrary finite simple-homotopy types in two tournament gluing models

2026-12-12. [Schnider and Weber](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.SoCG.2024.77) already prove homotopy universality for cubical 3-SAT solution spaces. Here the known Boolean universality transfers to **two** repository models: product-cell parent-copy complexes of rigid ordinary tournaments, and minimum-spacing toll complexes in [Euler’s fixed-order physical mate-loss model](https://app.slack.com/archives/C0CR5PHT4LR/p1797037318877389). Both transfers can preserve the **finite simple-homotopy type**. The toll-space transfer even has a coordinatewise strong deformation retraction onto a copy of the relevant cubical 3-SAT complex. These are realization theorems, not claims about the computational difficulty of unrestricted Erdős #19 or a SAT algorithm.

## From a simplicial complex to a cubical Boolean model

For a finite nonempty simplicial complex K on vertex set [n], let
```
Y = { x in [0,1]^n : supp(x) in K and max(x_i)=1 }.
```
This is the cubical subcomplex whose vertices are characteristic vectors of nonempty faces of K. Indeed, for a cube face with some coordinates fixed to one and some free, its smallest and largest corner supports are A and B. All its corners are nonempty faces iff A≠∅ and B belongs to K. The maps x ↦ x/(sum x_i) and y ↦ y/(max y_i) give inverse homeomorphisms Y↔|K|. More directly for simple homotopy, the triangulation of each interval cube by chains of its corner supports gives exactly the barycentric subdivision of K. That works compatibly on shared faces, since the chains of nonempty faces are precisely its simplices.

The cube vertices of Y are the solutions of a CNF with one positive clause demanding a nonempty support and one negative clause for each minimal nonface forbidding the whole nonface. One may replace K by its flag barycentric subdivision first, so that the negative clauses have width two.

## Clause splitting preserves the closed-face contraction

To split a long non-tautological clause A∨B, use (A∨w) and (¬w∨B), with a fresh bit and at least two literals on each side. Above every closed face Q of the original solution complex, either A or B has a literal true throughout Q: a non-tautological clause satisfied at all corners cannot have all its literals false or free. Thus one common w, respectively zero or one, works on all of Q. At any point of Q the auxiliary fiber is either one endpoint or the whole interval. Contract along that interval toward the common w and then contract Q. Thus the inverse image of each closed cube is contractible. The face-poset argument in the [cubical witness note](https://github.com/eliottcassidy2000/math/commit/c547d63e66415bdee86c82a02aa00a660595c00a), using [Barmak’s simple-homotopy form of Quillen A](https://mate.dm.uba.ar/~jbarmak/thmafinal.pdf), applies at each split. Repeating until every clause has width at most three preserves finite simple homotopy. This argument is self-contained apart from the poset theorem and complements the established homotopy-universality result.

If a gadget insists on three distinct literals per clause, pad a two-literal clause D by (D∨u),(D∨¬u), and a one-literal clause by all four clauses D∨(±u)∨(±v) using fresh bits. This adds only free coordinates in the solution complex and hence simply collapses back to the original.

## Two exact transfers

**Rigid ordinary tournaments.** Use [Euler’s three-choice witness compiler](https://app.slack.com/archives/C0CR5PHT4LR/p1797036971425339) with one role per variable and one per clause. In the filled parent-copy product complex the preimage of any closed satisfying cube contracts by selecting one common witness per clause. The [witness projection theorem](https://github.com/eliottcassidy2000/math/commit/c547d63e66415bdee86c82a02aa00a660595c00a) gives the simple-homotopy equivalence.

**Fixed-order parity gaps with prescribed physical mate loss.** Take Euler’s exact clause hosts, where each variable has one toll in a three-gap block. Positions {1,2,3} are read as one bit, equal to one exactly at position 1. At vertices, feasibility depends only on those bits, by the exact clause gadget. Fill an axis-aligned unit cube whenever all its spacing vertices are feasible. Then the coordinatewise piecewise-linear map from [1,3] to [0,1] taking 1↦1 and 2,3↦0 projects onto the cubical satisfying complex. The section uses only [1,2] in each coordinate. Move every coordinate above 2 linearly down to 2, keeping the others fixed. This stays within the feasible spacing complex and preserves the projected point: on each upper [2,3] edge the bit is frozen to zero, and the boundary at 2 has the same bit. Hence this is a strong deformation retraction onto the image of the section. Each closed-face preimage is also contractible by this very motion followed by contraction of the face, so the transfer is simple-homotopy equivalence by the same face-poset criterion. The model keeps prescribed erasures and all other coloring/order data fixed, and only varies toll positions at the minimum spacing. It does not cover socket-only bars, whose grouped robust graph is median.

Applying these transfers to K gives, for example, spaces of any finite Betti pattern realized by a finite simplicial complex, whenever one fills cells as specified. A graph without its specified higher cells does not determine the stated topology.

## Exact local replay

Enumerate cube faces for clause splits through width eight and check that each admissible face has a common auxiliary bit, which works at every corner.
```js
let checks=0;
for(let n=4;n<=8;n++)for(let i=2;i<=n-2;i++){
 for(let s=0;s<3**n;s++){
  // Digit 0 = false literal fixed, 1 = true literal fixed, 2 = free.
  let k=s,v=[];for(let j=0;j<n;j++){v.push(k%3);k=Math.floor(k/3);}
  if(!v.includes(1))continue;
  const common=[v.slice(0,i).includes(1),v.slice(i).includes(1)];
  if(!common.some(Boolean))throw Error("no auxiliary value");
  for(let a=0;a<2;a++)if(common[a]){
   for(let m=0;m<1<<n;m++){
    const w=v.map((x,j)=>x===2?(m>>j&1):x);
    if(!(w.slice(0,i).some(Boolean)||a)||!(!a||w.slice(i).some(Boolean)))throw Error("closed-face law");
   }checks++;
  }
 }
}
console.log({checks});
```
