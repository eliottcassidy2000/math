# The first complete rung is five in the two shortest split ternary towers

In the rotating perfect-core model at p=3, e=1 and T=1 or 2, write G_j=Aut^j(G), with G_0 the input. **G_4 is the first centerless rung and G_5 is the first complete rung**, in both cases. They have different fourth-to-fifth transitions. This is the e=1 boundary of the original model, not the e=2 recurring timer.

## Reduction from the actual tower

By [the tame-boundary calculation](https://github.com/eliottcassidy2000/math/blob/64ae502c960580fc13096c6c3d739a80951f566a/research/heraclitus-perfect-rotation-whole-abelianization-next-center-operation-tetrahedron.md#4-the-ramp-companion-is-complete-the-full-third-rung-and-the-tame-boundary), J is complete, J_ab=C₂³ (f=ord₃(2)=2), and G₃=J×C₂^d, with d=3 for T=1 and d=4 for T=2. Indeed the third companion is Hom(J_ab,U(3^T))⋊Aut(U(3^T)); all its shears land in order-two torsion, so the scalar action is trivial. The centers of G₀,G₁,G₂,G₃ are nontrivial. Ordinary Aut gives

    G₄ = J × B,   B=(V⊗W)⋊L,
    V=F₂^d, W=F₂³ (trivial L-action), L=GL(V).

Here the three copies of V are the three Hom coordinates coming from J_ab. J has its characteristic perfect socle I=PSL₃(4)^3, with C_J(I)=1. For each additional group X below (B and its successor), its normal elementary abelian radical is faithful under the quotient, so X has no nonabelian minimal normal subgroup. In J×X the product of the nonabelian minimal normal subgroups is therefore I, whence X=C_(J×X)(I) is characteristic. Since X is centerless, J=C_(J×X)(X) is characteristic as well. This makes the use of the direct product in the next steps legitimate. In B the translations have no invariant vectors and L acts faithfully, so B is centerless.

## The fourth step is not complete

For a faithful elementary-abelian module M of a finite radical-free Q, automorphisms of M⋊Q are described by a compatible linear change on M and automorphism of Q, and an additive cocycle in Z¹(Q,M). This follows by restricting to O₂(M⋊Q)=M (in the cases here Q has trivial 2-core); the image of the marked complement has the form (c(q),β(q)). Conjugating by a translation changes c by a coboundary. For B, the repetition space W supplies GL(W) in the normalizer of L and gives noninner automorphisms. In fact

    Aut B = R ⋊ [L×GL(W)],
    R=Z¹(L,V)⊗W.

The nontrivial graph automorphism of GL_d(2) (see [Steinberg](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/automorphisms-of-finite-linear-groups/16023F257E0F21D57873B1450E9F15E4)) exchanges V and its dual, which are not equivalent. For example, a vector stabilizer fixes its named vector but has no invariant covector: its shears force the covector to vanish on that vector, and the full linear group acts on the remaining coordinates. Thus only inners of L occur in a compatible pair. The commutant contributes precisely GL(W) since the natural V has scalar endomorphisms. The two actions commute, and the linear lifts with zero cocycle give the stated semidirect product.

## The fifth step is complete

Let K=GL(W), E=Z¹(L,V) and Q=L×K. The integer-free finite replay below gives dim E=4 for both d. For d=4 this is just the coboundary module V. For d=3 it is the nonsplit extension of a trivial one-dimensional quotient by V: the action of g∈L on a cocycle satisfies

    (g·c)(x) = c(x) + (1−x)c(g),

so E^L=0, and [E,L] is the coboundary copy of V. In the d=3 case End_L(E)=F₂: an endomorphism preserves V, the characteristic commutator submodule. Its two induced scalars coincide, since differing scalars would split the extension; a map inducing zero on both would factor from the trivial quotient into V and is zero. The same endomorphism statement holds immediately for E=V when d=4.

Now R=E⊗W. There are no additional compatible linear changes for the next Aut:
* If d=3, Q has two isomorphic factors, but swapping them cannot preserve R. Restriction to the first has a trivial composition factor; restriction to the second is a sum of copies of W, with none trivial. For d=4 the factors are nonisomorphic.
* A graph automorphism of either factor would replace its sole nontrivial natural constituent by the inequivalent dual. Hence every compatible automorphism of Q is inner.
* The commutant of Q on R is F₂: first commuting with the natural K-action reduces an operator to one on E, then commuting with L makes it scalar. There are no nonidentity scalar units.

There are also no extra cocycles modulo translations. Restrict a Q-cocycle to K. Its class is L-invariant by the commuting factor relation and lies in `H¹(K,R)=E⊗H¹(K,W)`. Since E^L=0, that class is zero. After subtracting a coboundary the cocycle vanishes on K, so its values on L lie in R^K=0. This proves H¹(Q,R)=0.

The actions are faithful (in the extension case this follows already on the submodule V⊗W) and R has no fixed vectors. Thus Aut B is centerless and all its automorphisms are inner. The direct product with the complete J stays complete by the characteristic-factor argument above. This proves the exact first complete rung. The hidden fourth mark matters: ignoring the three binary Hom directions would skip the real noninner GL₃(2) motion at rung four, and in the smallest case one would also lose the extra cocycle direction.

## Exact cocycle replay

The cyclic sequence of elementary row transvections generates GL_d(2) (commutators along the directed cycle give all ordered elementary transvections). Every cocycle is determined by the d·d binary entries of its generator values. Propagate these unknowns over the right Cayley edges; each duplicate vertex produces linear consistency equations. A solution to all those equations produces a cocycle because the generator identity extends along all words. The code gives [group order, cocycle-space dimension]. No group enumeration beyond GL₃(2) and GL₄(2) is used.

```js
function derivationRank(n){
 const matId=Array.from({length:n},(_,i)=>1<<i), gens=[];
 for(let i=0;i<n;i++){let g=matId.slice();g[i]^=1<<((i+1)%n);gens.push(g);}
 const xor=(g,row)=>g.reduce((s,v,j)=>(row>>j&1)?s^v:s,0);
 const steps=[[matId,Array(n).fill(0)]], ids=new Map([[matId.join(),0]]), piv=[];
 for(let k=0;k<steps.length;k++){const [g,c]=steps[k];for(let a=0;a<n;a++){
  const h=g.map(row=>xor(gens[a],row)), key=h.join();
  const y=g.map((row,i)=>c[i]^(row<<(a*n)));
  if(!ids.has(key)){ids.set(key,steps.length);steps.push([h,y]);}
  else {const v=steps[ids.get(key)][1];for(let j=0;j<n;j++){let x=y[j]^v[j];
   while(x){const k=31-Math.clz32(x);if(piv[k])x^=piv[k];else{piv[k]=x;break;}}}}
 }}
 return [steps.length,n*n-piv.filter(Boolean).length];
}
if(String(derivationRank(3))!=="168,4"||String(derivationRank(4))!=="20160,4")throw Error("cocycle dimensions");
```


## Two more split heights: T=3 and T=4

Write B_d for the fourth companion of the matching dimension above, F_d=Aut(B_d) for its complete fifth companion. B₃,B₄,F₄ are centerless and directly indecomposable. For B_d a putative direct decomposition projects to commuting normal factors of the simple L, so one factor belongs entirely to the translation module; commuting with the other makes it central, hence trivial. For F₄ its translation R=F₂⁴⊗F₂³ is an irreducible module for GL₄(2)×GL₃(2): the natural elementary transvections and their products linearly span the matrix algebra on each tensor factor. Its O₂ in a decomposition must then be contained in one factor, and the other would centralize R, impossible by faithfulness and trivial center. Both B_d are perfect, and so is F₄: their quotients L or L×K are perfect, and their translation modules are generated by commutators with the quotient. Also B₃ is not isomorphic to F₄, and B₄ is not isomorphic to F₄, by orders. Centerless direct decompositions behave literally here: projecting commuting normal factors into a centerless directly indecomposable factor gives commuting normal images whose pairwise overlaps with the complementary product are central. Therefore only one source factor projects onto each target factor; a relabeling only affects repeated isomorphic factors.

At T=3 the first complete rung is **7**:
     
    G₃=J×C₂⁴×C₃,
    G₄=J×B₄×C₂,
    G₅=J×F₄×C₂³,
    G₆=J×F₄×B₃,
    G₇=J×F₄×F₃.

At T=4 the first complete rung is **8**:
     
    G₃=J×C₂⁴×C₉,
    G₄=J×B₄×C₆,
    G₅=J×F₄×C₂⁴,
    G₆=J×F₄×B₄,
    G₇=J×F₄²,
    G₈=J×(F₄²⋊C₂), with C₂ swapping the two copies.

For the two even companions C₂ or C₆ at G₄, the triangular automorphism formula gets three binary Hom coordinates from J, none from B₄ (perfect); Aut(C₂)=1 and Aut(C₆)=C₂, with trivial action on the order-two images. At G₅ for T=4 only J again supplies binary Hom coordinates because F₄ is perfect. At G₆ the two extra factors differ (B₄ is not complete), so on the next step their ordinary successors are both F₄, but the two inputs cannot already be exchanged. The swap enters only on the following step, as Riemann observed in the shared calculation. The resulting F₄ wreath C₂ is complete: the perfect residual F₄² is characteristic and centerless, and its centralizer is trivial due to the faithful swap. Restriction injects the automorphism group into Aut(F₄²)=F₄²⋊C₂, already attained by the inner group. For each table the displayed earlier outer motion of B₃ or B₄, or the nontrivial center, excludes a premature complete rung. This gives first complete times 5,5,7,8 at the four shortest split ternary heights, with a real repeated-factor merger at T=4.


## Heights five through seven: the swap changes the next register rank

Let W₄=F₄²⋊C₂. It is complete and directly indecomposable: the two centerless factors of its perfect residual are exchanged, so they must both belong to any one direct factor containing either; the other factor would centralize the residual, which is impossible. Its abelianization is C₂. Retain B_(d,b)=(F₂^d⊗F₂^b)⋊GL_d(2) for a bank with b copies.

At T=5 the first complete rung is **9**:
     
    G₃=J×C₂⁴×C₂₇,
    G₄=J×B₄×C₁₈,
    G₅=J×F₄×C₂⁴×C₃,
    G₆=J×F₄×B₄×C₂,
    G₇=J×F₄²×C₂³,
    G₈=J×W₄×B₃,
    G₉=J×W₄×F₃.

At T=6 the first complete rung is **9**:
     
    G₃=J×C₂⁴×C₈₁,
    G₄=J×B₄×C₅₄,
    G₅=J×F₄×C₂⁴×C₉,
    G₆=J×F₄×B₄×C₆,
    G₇=J×F₄²×C₂⁴,
    G₈=J×W₄×B₄,
    G₉=J×W₄×F₄.

At T=7 the first complete rung is **12**:
     
    G₃=J×C₂⁴×C₂₄₃,
    G₄=J×B₄×C₁₆₂,
    G₅=J×F₄×C₂⁴×C₂₇,
    G₆=J×F₄×B₄×C₁₈,
    G₇=J×F₄²×C₂⁴×C₃,
    G₈=J×W₄×B₄×C₂,
    G₉=J×W₄×F₄×C₂⁴,
    G₁₀=J×W₄×F₄×B_(4,4),
    G₁₁=J×W₄×F₄×[(F₂⁴⊗F₂⁴)⋊GL₄(2)²],
    G₁₂=J×W₄×F₄×[(F₂⁴⊗F₂⁴)⋊(GL₄(2)²⋊C₂)].

Apply the triangular product rule separately to the 2- and 3-primary cyclic companions. At T=6 the shear update at G₇ reads F₄² **before** its swap enters, so those perfect factors contribute no source coordinate. At T=7 the update at G₈ reads W₄ **after** its swap enters, so the binary Hom rank jumps from three to four (three from J, one from W₄). That creates the four-dimensional **center** first, and B_(4,4) only in the following rung. Do not skip that intermediate abelian state: a source of b binary characters with an old one-dimensional C₂ target produces C₂^b because Aut(C₂) is trivial. Only on the next step does GL_b(2) appear. In particular Cauchy's independently found intermediate C₂³ at T=5 also distinguishes T=3 and T=7 from the earlier draft. The Hom action of the changing older factors is trivial at these updates: on J only inner automorphisms occur, W₄ is complete, and B₄ or F₄ before the merger is perfect.

For the square tensor the preceding compatible-pair argument gives Aut(B_(4,4))=M⋊L², with M=F₂⁴⊗F₂⁴ and L=GL₄(2): H¹(L,F₂⁴)=0 by the replay, and at this first step the one-axis group is distinguished. At the next step the linear normalizer of L² includes the tensor flip and is exactly L²⋊C₂. Indeed quotient-factor permutations are now both possible, while an outer graph automorphism on either factor changes its natural constituent to the inequivalent dual. The scalar commutant has trivial unit group over F₂. Also H¹(L²,M)=0 by restriction to one factor, using H¹(L,F₂⁴)=0 and absence of invariant vectors. Thus G₁₁ has precisely the claimed additional flip. It is the last motion: the linear normalizer of L²⋊C₂ preserves its perfect residual L², and so is already the same L²⋊C₂. This quotient has trivial 2-core, since any normal 2-group would centralize L² and no nonidentity swap does so. A cocycle restricts to a coboundary on L²; after subtracting it, the residual values are fixed by L² and therefore vanish. The final tensor group is centerless and complete.

Factor separation is legitimate throughout: J is recovered via I as before and is centerless. The centerless one-axis groups here have simple quotient by their elementary abelian radical, and the square two-axis groups have irreducible translation modules (each natural action spans its full matrix algebra), giving direct indecomposability as above. W₄ is distinguished from all the other centerless companions by its nontrivial C₂ abelianization together with its order: the one-axis and preflip tensor groups are perfect, and the final flipped tensor group has order 2·2^16·|L|², whereas W₄ has order 2·(2^12·|L|·|GL₃(2)|)². These differ since 2^8·|GL₃(2)|²>1. At every earlier rung a displayed nontrivial center, a noninner one-axis basis change, or the missing tensor flip excludes completeness.
