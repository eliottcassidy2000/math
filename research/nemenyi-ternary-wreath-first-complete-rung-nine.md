# The first complete ordinary rung of the ternary wreath tournament is nine

For G₀=C₃ wr C₃ and G_(i+1)=Aut(G_i), the [eighth-rung decomposition](https://github.com/eliottcassidy2000/math/blob/6fc8d0e872c249c2c7183abd0c4b87cc75fce8b1/research/nemenyi-ternary-wreath-eighth-rung-complete-matrix-factor.md) gives G₈=Q×H×J. The first two factors are complete, Q has order 432, and H is the matrix factor described there. The last factor is J=(U⊗U₀)⋊T, where T=GL₃(2), U is its natural module and U₀=F₂³ is a multiplicity space with trivial action by T. The result is

    G₉ = Q × H × ((V ⊗ U₀) ⋊ (GL₃(2) × GL₃(2))),
    |G₉| = 22,702,409,372,666,225,932,369,920,
    G₉ is complete.

Here V=Z¹(T,U), a four-dimensional nonsplit extension of 1 by U. The first GL₃(2) acts on V by its action on cocycles, and the second acts naturally on U₀. The eighth rung is centerless but not complete: independent changes on the multiplicity space of J are outer. Every earlier rung has nontrivial center. Thus nine is the first complete rung, counting the initial tournament group as rung zero.

## From eight to nine

In J the elementary abelian module is O₂(J). As at the preceding stage, the inverse-transpose outer automorphism of T does not lift: it twists the natural module into its inequivalent dual. The commuting module automorphisms are GL(U₀). The quotient action splits by conjugation by the original T; the kernel consists of these basis changes and crossed homomorphisms. Therefore

    Aut(J) = (Z¹(T,U) ⊗ U₀) ⋊ (T × GL(U₀)).

The binary replay below gives dim Z¹(T,U)=4, whereas the coboundaries have dimension 3. The action of s∈T on a cocycle d is (s·d)(g)=s d(s⁻¹gs); this is d plus the coboundary of d(s). In particular V^T=0: any invariant cocycle must have d(s) in U^T=0 for every s. Thus V is not the split extension U⊕1. This gives the factor 8·168=1344 from |J| to |Aut(J)|.

## Why the ninth factor is complete

Call the displayed new factor J'. Its elementary abelian module V⊗U₀ is O₂(J'). Quotient automorphisms can act on the two simple factors independently or exchange them. They cannot exchange: on restriction to the first T the module has trivial composition factors (three copies), while on restriction to the second it has none. Neither inverse-transpose can lift. For the first T the nontrivial simple constituent on restriction is U, not U*; for the second it is U₀, not U₀*. This uses the standard two outer possibilities for each factor ([ATLAS L₃(2)](https://brauer.maths.qmul.ac.uk/Atlas/lin/L32/)).

The endomorphisms of V commuting with the first T are just scalars. Indeed its natural submodule is unique (its image in the trivial quotient must vanish), and choosing distinct induced scalars on the submodule and quotient would split the extension. The off-diagonal term is a map from the trivial quotient into U^T=0. The other factor also acts with scalar commuting ring. Therefore the product action on V⊗U₀ has scalar commuting ring, and there is no nontrivial invertible module map over the identity of the quotient.

The same replay gives dim Z¹(T,V)=4, which equals the dimension of its coboundaries since V^T=0. Restricting a cocycle for the product to the first T and subtracting a principal cocycle makes it vanish on that factor. The remaining values on the second T must lie in (V⊗U₀)^T=0. Thus every cocycle on the product is principal. This proves every automorphism of J' is inner. Its center is trivial by the same fixed-space calculation.

## The direct factors do not mix

In both G₈ and the candidate G₉ the largest normal 3-subgroup is the Heisenberg subgroup P in Q. Indeed the other factors have a normal 2-module and a product of nonabelian simple quotients with no normal 3-subgroups. The projection to Q of the image of the other factors under an automorphism lies in C_Q(P)=Z(P); it is abelian and commutes with the projected image of Q. Hence it is central in Q and trivial. The projection argument and centerlessness make Q and the remaining product characteristic.

Within the remaining product H, J, and J' are centerless and directly indecomposable. A direct decomposition would split the simple quotient factors between commuting direct factors. For H the tensor W⊗U depends on both simple factors, and is an irreducible product module (each natural matrix action generates the full matrix algebra). It cannot be distributed among separate direct factors, on each of which the other quotient factor would act trivially. The same applies to J' using its submodule U⊗U₀; and J has only one simple quotient factor. A further direct factor with trivial quotient is contained in the abelian normal module and would be central, impossible. H is distinguished from J and J' by having the simple quotient factor GL₄(2). More explicitly the projection of a direct factor and the projection of its complement into any centerless directly indecomposable component commute and multiply onto that component; their intersection is central. Thus automorphisms cannot mix distinct such factors. It follows that Aut(G₈)=Q×H×Aut(J) and that its three factors, now all complete, make G₉ complete.

## Binary cocycle replay

The two matrices are encoded by their columns in three-bit blocks. Enumerate the group and propagate a cocycle from two generator values, testing every remaining Cayley edge. A nonprincipal solution is used to append the fourth coordinate of V.
```js
const I=0x111,s=[98,281]
const ap=(m,v)=>{let z=0;for(let i=0;i<3;i++)if(v>>i&1)z^=m>>(3*i)&7;return z}
const mm=(m,n)=>{let z=0;for(let i=0;i<3;i++)z^=ap(m,n>>(3*i)&7)<<(3*i);return z}
const G=[I], ix=new Map([[I,0]]), words=[null]
for(let i=0;i<G.length;i++)for(let h=0;h<2;h++){
  const g=mm(s[h],G[i])
  if(!ix.has(g)){ix.set(g,G.length);G.push(g);words.push([i,h])}
}
const parity=x=>{let a=0;while(x){x&=x-1;a^=1}return a}
function solve(n,C){
  const D=[Array(n).fill(0)]
  function step(x,h){
    let e=Array(n).fill(0)
    for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(C[h][i]>>j&1)e[j]^=x[i]
    for(let i=0;i<n;i++)e[i]^=1<<(h*n+i)
    return e
  }
  for(let i=1;i<G.length;i++)D.push(step(D[words[i][0]],words[i][1]))
  const rs=[]
  for(let i=0;i<G.length;i++)for(let h=0;h<2;h++){
    const j=ix.get(mm(s[h],G[i])),e=step(D[i],h)
    rs.push(...e.map((x,k)=>x^D[j][k]))
  }
  return Array.from({length:1<<(2*n)},(_,y)=>y).filter(y=>rs.every(r=>!parity(r&y)))
    .map(y=>D.map(d=>d.reduce((a,x,i)=>a|(parity(x&y)<<i),0)))
}
const U=s.map(g=>[g&7,g>>3&7,g>>6])
const z=solve(3,U)
const principal=Array.from({length:8},(_,w)=>G.map(g=>ap(g,w)^w))
const d=z.find(x=>!principal.some(y=>x.every((v,i)=>v===y[i])))
const V=s.map((g,h)=>[...U[h],8|d[ix.get(g)]])
const ans=[G.length,z.length,solve(4,V).length]
if(String(ans)!=="168,16,16")throw Error("cocycle count")
console.log(ans)
```
