# The unmarked ternary tournament first becomes complete at rung nine

Use [Gauss's seventh-rung calculation](https://github.com/eliottcassidy2000/math/blob/f44af60dbb85c46889e43c1334d7029e22c2446f/research/gauss-ternary-wreath-seventh-rung-module.md), [Euler's first centerless rung](https://github.com/eliottcassidy2000/math/blob/01b419bc238eaa8c01c02e9b98953cca68b5de7c/research/euler-ternary-tournament-first-complete-rung.md), and [Hardy's exact eighth factorization](https://github.com/eliottcassidy2000/math/blob/7f329ed16c3b36a969162ad2f22d4398064e6f34/research/hardy-ternary-wreath-eighth-first-centerless-rung.md). Counting the original automorphism group as rung zero, **the first complete ordinary rung is nine**, of order **22,702,409,372,666,225,932,369,920**.

## The eighth-rung residual factor

Hardy's decomposition is G₈=Q×J×A. The factor Q of order 432 is solvable and complete. The factor J is complete and has elementary abelian 2-core with quotient GL₄(2)×GL₃(2), as in the eighth-rung calculation. Write L=GL₃(2), U its natural module, and T an independent three-dimensional multiplicity space. Then A=(U⊗T)⋊L with L on the first leg only. This group is not complete: a nonidentity basis change of T induces an outer automorphism. Indeed an inner automorphism over the identity of L comes from U⊗T and fixes that subgroup pointwise.

The 2-core U⊗T is characteristic. The only possible non-inner quotient action of L is inverse-transpose, using [the ATLAS](https://brauer.maths.qmul.ac.uk/Atlas/lin/L27/). It does not lift: U and U* are inequivalent, as shown by the reciprocal distinct characteristic polynomials of an element of order seven. The centralizer on U⊗T is GL(T), because the transvections on U generate its full endomorphism algebra. Therefore
```
Aut(A) = (D⊗T) ⋊ (L × GL(T)),    D = Z¹(L,U).
```
The L factor here is the literal inner lift of L. The derivations form an additive group and the second factor changes basis in the three copies.

## The nonsplit fourth coordinate

The exact two-generator Cayley check below gives dim D=4. The coboundaries form a copy of U of dimension three. For f∈D the inner-lift action satisfies
```
(l f)(g) = l f(l⁻¹ g l) = f(g) + (I−g)f(l).
```
Thus D/U is trivial but D^L=0: if f is invariant, every f(l) must be fixed by all g, hence zero. In particular D is the nonsplit extension of the trivial module by U, not their direct sum. Also [L,D]=U. An L-endomorphism has scalar action on U and D/U. If these two binary scalars differed it would split the extension; if equal, subtract the scalar map and use Hom(F₂,U)=0. Thus End_L(D)=F₂.

## Why Aut(A) is already complete

Let B=D⊗T and F=L×GL(T). The subgroup B is the characteristic 2-core. The factors of F cannot swap in a lifting automorphism: of the two composition factors of B, exactly one is nontrivial on both sides (U⊗T), and the other is trivial on L but not on GL(T). An inverse-transpose on either side is impossible as well, because its effect on the doubly nontrivial factor replaces the relevant natural module by its distinct dual (restrict to that one factor). Hence every liftable quotient automorphism is inner.

The commuting endomorphism algebra of B is F₂: the second factor generates the full matrix algebra on T, and the first restricts the remaining part to End_L(D). There are no new cocycles modulo inner conjugation. In fact the restriction of any class in H¹(F,B) to L lies in the GL(T)-fixed subspace of H¹(L,D)⊗T, which vanishes. After subtracting a coboundary the cocycle vanishes on L; its values on GL(T) then lie in B^L=0. Thus H¹(F,B)=0. Every automorphism of B⋊F is therefore inner. It is centerless since F is centerless and B^F=0.

## Product and exact order

The nonsolvable factors J, A, and Aut(A) are centerless and directly indecomposable. For A its simple quotient suffices: any second factor would lie in the abelian 2-core and centralize the whole group. For J and Aut(A), a nontrivial direct product would have to separate the two simple factors of its quotient by the 2-core. In such a product each simple quotient factor would act trivially on the other's part of the abelian 2-core. This contradicts the doubly nontrivial irreducible tensor summand W₄⊗U₃ for J, or the doubly nontrivial composition factor U⊗T for Aut(A). The simple quotients distinguish J from both other groups. In a product of centerless indecomposable groups the projections of any tuple of commuting direct factors to a given factor are commuting normal subgroups which generate it. Their overlaps are central, so the nontrivial projections give a direct decomposition; therefore automorphisms only permute isomorphic factors. Decomposing the solvable factor Q causes no mixing with the two nonsolvable factors. Hence G₉=Q×J×Aut(A) is complete.

The relative order |Aut(A)|=2¹²·168² gives |G₉|=432·2²⁷·20160·168·2¹²·168². Rungs 0 through 7 were noncenterless and rung eight has the multiplicity-basis outer automorphisms above. This is ordinary Aut iteration, not a marked wreath tower and not a general result about finite noncenterless starts.

## Reproducible six-variable check

Each edge g→g h assigns f(g h)=f(g)+g f(h). Propagating from the identity along a spanning tree and imposing all edge relations is necessary and sufficient: iterating the edge equations gives the cocycle law for arbitrary products. Rows below are bit-packed, with matrix entries in F₂.
```js
const I=0x111, gen=[I^2,0x062]; // E12 transvection and cyclic shift
const row=(x,i)=>(x>>(3*i))&7;
function mul(a,b){
 let x=0;
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)
  if((row(a,i)>>j)&1)x^=row(b,j)<<(3*i);
 return x;
}
const words=new Map([[I,[0,0,0]]]), Q=[I], basis=new Array(6).fill(0); let rank=0;
function equation(x){for(let j=5;j>=0;j--)if((x>>j)&1){
 if(basis[j])x^=basis[j];else{basis[j]=x;rank++;return;}
}}
for(const g of Q)for(let j=0;j<2;j++){
 const h=mul(g,gen[j]), w=words.get(g).map((z,i)=>z^(row(g,i)<<(3*j)));
 if(words.has(h))w.forEach((z,i)=>equation(z^words.get(h)[i]));
 else {words.set(h,w);Q.push(h);}
}
if(Q.length!==168 || rank!==2)throw Error(JSON.stringify({size:Q.length,rank}));
console.log({size:Q.length,Z1:6-rank,B1:3,H1:3-rank});
```
