# The nine-vertex tournament's first complete ordinary rung is nine

The [eighth-rung proof](https://github.com/eliottcassidy2000/math/blob/7f329ed16c3b36a969162ad2f22d4398064e6f34/research/hardy-ternary-wreath-eighth-first-centerless-rung.md) identifies the unmarked ternary tournament tower at rung eight as H×L×B, with H and L the distinct complete factors in that proof. Every earlier rung has nontrivial center. Rung eight is centerless but noncomplete. **Rung nine is complete** and has order **22,702,409,372,666,225,932,369,920**.

## Why the factors cannot mix

Here B=(W⊗F₂³)⋊G, with W=F₂³ the natural module of G=GL₃(F₂) acting only on W. The three factors H,L,B are centerless, pairwise nonisomorphic, and directly indecomposable. For H, its characteristic normal Sylow 3-subgroup P is indecomposable (its center has order three, while any nontrivial finite 3-group has nontrivial center). In a direct decomposition P splits into the Sylow cores of the factors; any factor not housing P centralizes P and lies in Z(P), hence is trivial since H is centerless. For B its simple quotient by O₂ can lie in only one direct factor, and any other factor lies in the abelian module, hence is central and trivial. The same reasoning works for L if its two simple quotient factors lie on one side. If separated, their successive commutator actions on O₂ would multiply to zero, impossible on the tensor summand U⊗W: choose nonidentity natural actions g,h from the two distinct simple factors, so (g−I)⊗(h−I) is nonzero.

An automorphism of a direct product of centerless indecomposable groups permutes isomorphic factors: project its images onto a target factor; the images commute and together generate it, so their intersections are central and they give a direct decomposition. Here the orders distinguish the factors, so Aut(H×L×B)=H×L×Aut(B).

## Rung nine from a nonsplit four-dimensional module

Let X=Z¹(G,W), the binary space of crossed homomorphisms f(gh)=f(g)+g f(h). Its dimension is four by the exact replay below. Principal cocycles form a natural W of dimension three. Under the natural action of G on X,
```
(g·f)(x)=g f(g⁻¹xg)=f(x)+(x−I)f(g).
```
Thus X^G=0, since W^G=0, and the quotient X/W is trivial. The extension is nonsplit: a splitting would give a nonzero fixed vector. It follows that W is the unique simple submodule of X (any simple submodule outside it would inject into the trivial quotient) and End_G(X)=F₂. Indeed an endomorphism induces scalars on W and X/W, and unequal scalars would split the extension; after removing their common scalar the remaining map factors through Hom_G(F₂,W)=0.

The normal additive bank in B is O₂(B), hence characteristic. The quotient G has only the usual graph outer class ([ATLAS](https://brauer.maths.qmul.ac.uk/Atlas/lin/L32/)); it cannot lift since the natural module is not self-dual. After adjustment by G, the induced automorphisms of the bank are exactly the GL₃ basis changes on its multiplicity, together with the crossed homomorphisms into that bank. Consequently
```
Aut(B) ≅ (X⊗W') ⋊ (G×G'),   G'=GL₃(F₂),   W'=F₂³ natural for G'.
```
The first factor acts on X as just described, and the second acts on W'. Its order is 2¹²·168², a factor 8·168 above B.

## Completeness: both quotient factors are now forced

Put C=Aut(B). The additive bank X⊗W' is O₂(C). The quotient G×G' cannot be swapped by an automorphism of C: on the first factor the bank has a three-dimensional trivial quotient, while on the second it is four copies of a nontrivial simple module. The outer duality cannot occur on the first factor, since its socle consists of three natural copies and would turn into dual copies, or on the second, since there all copies are natural, not dual. Thus after adjusting by the quotient we have a commuting module automorphism and a crossed homomorphism.

The only module automorphism is the identity because the endomorphism algebras on X and W' are both F₂ (using a basis of one factor to check block intertwiners gives the tensor-product centralizer). All crossed homomorphisms are principal. To see this, first restrict to G'. Its cohomology class belongs to X⊗H¹(G',W'), and must be fixed by G: from f(gh)=f(hg) the difference between the class and its translate is a principal cocycle. Since X^G=0, that class vanishes. Subtract a principal cocycle to make f zero on G'. Its remaining values on G are then fixed by G', hence zero. This proves every automorphism inner. The quotient is centerless and the module has no fixed vector, so C is centerless.

Finally H,L,C are pairwise nonisomorphic complete groups; the same indecomposability argument works for C because both simple factors act nontrivially on its tensor bank. In a partition of its quotient, (g−I)(h−I) would have to vanish across the factor separation, but its action on X⊗W' is a nonzero tensor product. Therefore their product at rung nine is complete, and the known outer automorphism at rung eight makes it the first.

## Exact three-dimensional cocycle replay

The two matrices generate all 168 quotient elements. Assign six binary variables to the two generator values, propagate the cocycle identity along the full left Cayley graph, and eliminate the return-edge relations. The output is [168,4]; no large group in the tower needs to be enumerated.
```js
console.log((()=>{
const id=0x111,g=[0x62,id^8];
const act=(m,v)=>[0,1,2].reduce((a,i)=>a^((v>>i&1)?(m>>(3*i)&7):0),0);
const mul=(a,b)=>[0,1,2].reduce((w,i)=>w|(act(a,b>>(3*i)&7)<<(3*i)),0);
const data=new Map([[id,[0,0,0]]]),q=[id],rows=[];
for(let h=0;h<q.length;h++)for(let i=0;i<2;i++){
 const y=mul(g[i],q[h]),L=data.get(q[h]),V=Array.from({length:3},(_,j)=>(1<<(3*i+j))^
 [0,1,2].reduce((u,k)=>u^((act(g[i],1<<k)>>j&1)?L[k]:0),0));
 if(!data.has(y)){data.set(y,V);q.push(y);}else for(let j=0;j<3;j++)rows.push(V[j]^data.get(y)[j]);
}
const basis=new Map;for(let x of rows)while(x){const i=31-Math.clz32(x);if(basis.has(i))x^=basis.get(i);else{basis.set(i,x);break;}}
return [q.length,6-basis.size];
})())
```
