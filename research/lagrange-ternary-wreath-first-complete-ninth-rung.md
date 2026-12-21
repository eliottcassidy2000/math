# The unmarked ternary wreath tournament first reaches a complete group at rung nine

Counting the original tournament automorphism group at rung zero, the first complete ordinary rung is **9**, of order **22,702,409,372,666,225,932,369,920**. The eighth rung is centerless but not complete. The decisive point is a nonsplit four-dimensional module of GL₃(F₂), not a swap of two identical three-dimensional legs.

## Reduction to the one unfinished factor

Use [Hardy's eighth-rung factorization](https://github.com/eliottcassidy2000/math/blob/7f329ed16c3b36a969162ad2f22d4398064e6f34/research/hardy-ternary-wreath-eighth-first-centerless-rung.md), with complete factors H and L and remaining factor E=(U⊗W)⋊G. Here G=GL(U)=GL₃(F₂) acts on U and trivially on the multiplicity space W=F₂³. The groups H, L, E are centerless. The last two are directly indecomposable and cannot be exchanged (their quotients by their 2-cores are A₈×GL₃(F₂) and GL₃(F₂)). Indeed a nontrivial product decomposition partitions the simple quotient factors, since any summand with trivial quotient would be an abelian central summand. For L the A₈ factor has zero fixed space on the whole binary kernel, so all additive directions would have to lie on its side; the other simple factor acts nontrivially there, a contradiction. The factor H has order 432, too small to share an indecomposable factor with either. Direct decomposition of a centerless group is unique at the level of its indecomposable direct subgroups: projecting any other direct factorization onto an old indecomposable factor gives commuting subgroups whose product is that factor and whose pairwise intersections with products of the others are central. Exactly one projection can be nontrivial, and reversing the argument matches the factors. Therefore the unfinished step is exactly Aut(E).

## One new cocycle dimension per multiplicity coordinate

Let Z=Z¹(G,U). The replay below counts dimension four (principal dimension three). The 2-core of E is U⊗W. The outer inverse transpose of G cannot occur on E because it exchanges the natural and dual representations, which are inequivalent, as in Hardy's argument. Thus
```
Aut(E) = (Z ⊗ W) ⋊ (G × GL(W)).
```
This follows by normalizing the quotient action with G; the equivariant basis changes act on W and the complement changes are exactly the cocycles. The natural action of G on Z in this formula is a⋅f(x)=a f(a⁻¹xa). By the cocycle identity this equals f(x)+(x−1)f(a) in characteristic two. Hence the principal subspace is U, the quotient Z/U is trivial, and Z^G=0: an invariant cocycle has f(a) fixed by every x for all a, so is zero. Consequently Z is a nonsplit extension of the trivial one-dimensional module by U, and [G,Z]=U. Its endomorphism algebra is F₂: maps preserve U, are scalar there and on the quotient, and unequal scalars would split the extension; a remaining map from the quotient into U would be zero. In particular Z is not self-dual and its unique nontrivial simple composition factor is U rather than U*.

## The ninth factor is complete

Write F=(Z⊗W)⋊(G×GL(W)). Its additive kernel is characteristic as the 2-core. The two simple quotient factors can no longer be exchanged even though they have the same order: the first factor has coinvariant space (Z/U)⊗W of dimension three, whereas the second factor has zero coinvariants. Neither inverse transpose lifts, since restriction to the first factor has nontrivial composition factors U, not U*, and to the second factor has W, not W*. With the quotient action adjusted by inner automorphisms, the kernel has only scalar equivariant endomorphisms: commuting with the second factor first gives End(Z)⊗I_W, and commuting with the first then gives F₂.

For the cocycle obstruction, restrict a cocycle of the product to the second factor. Its cohomology class is fixed by the first factor, by the cocycle identity for commuting elements. But H¹(GL(W), Z⊗W)=Z⊗H¹(GL(W),W), with the first factor acting on Z only, so the fixed class is zero. Subtract a principal cocycle to make the restriction zero. Values on the first factor must now be fixed by the second factor, and that fixed subspace is zero. Thus all cocycles are principal. The same absence of fixed vectors and the centerless quotient give Z(F)=1. This proves completeness.

The factor F is directly indecomposable by the same splitting criterion as for L, since each simple factor has zero fixed space on the additive kernel and the other acts nontrivially. Its quotient by its 2-core has two order-168 simple factors, so F is not isomorphic to L. Neither can match any factor of H. Hence H×L×F is complete. Its order is 432·2²⁷·20160·168·2¹²·168², and the eighth rung was strictly smaller and had outer automorphisms; all earlier rungs had nontrivial center.

## Independent GL₃ cocycle replay

The two explicit matrices generate the entire order-168 group. A value on each generator contributes three formal binary coordinates, and propagation over its Cayley graph gives every constraint on these six coordinates. The rank is two, so there are four free coordinates. Every assignment satisfying the return edges extends to a cocycle by induction on words.

```js
function small(){
const I=0b100010001,act=(m,x)=>[0,1,2].reduce((s,i)=>x>>i&1?s^((m>>(3*i))&7):s,0),mul=(a,b)=>[0,1,2].reduce((s,i)=>s+(act(a,b>>(3*i)&7)<<(3*i)),0);
const gens=[2+(4<<3)+(1<<6),I^8], data=new Map([[I,[0,0,0]]]), queue=[I],mem=[];
let rr=0;const add=x=>{while(x){const j=31-Math.clz32(x);if(mem[j])x^=mem[j];else{mem[j]=x;rr++;break;}}};
for(let i=0;i<queue.length;i++)for(const [j,g] of gens.entries()){const y=mul(g,queue[i]),v=data.get(queue[i]),w=[0,1,2].map(a=>v.reduce((s,x,b)=>act(g,1<<b)>>a&1?s^x:s,1<<(j*3+a)));if(!data.has(y)){data.set(y,w);queue.push(y);}else w.forEach((x,i)=>add(x^data.get(y)[i]));}
return [queue.length,6-rr]
}
if(JSON.stringify(small())!=="[168,4]") throw Error("cocycle");
if(432n*2n**27n*20160n*168n*2n**12n*168n**2n!==22702409372666225932369920n)throw Error("order");
```
