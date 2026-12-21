# The first complete ternary tournament rung is nine

Count the unmarked nine-vertex tournament's automorphism group (order 81) as rung zero. Starting from [Hardy's seventh-rung decomposition and replay](https://github.com/eliottcassidy2000/math/blob/f60dbc11b44261b7845529d1ea4aff86b4d56bd2/research/hardy-ternary-wreath-seventh-ordinary-aut-rung.md), the next two ordinary groups have orders **16,891,673,640,376,656,199,680** and **22,702,409,372,666,225,932,369,920**. Rung eight is centerless but not complete. **Rung nine is complete**; thereafter the canonical inner maps are isomorphisms. This is one finite tournament tower, not a halting reduction or a theorem about every tournament.

Use the following notation: Q is the complete solvable factor of order 432 with binary abelianization C₂²; G=GL₄(2), J=GL₃(2); U and V are their respective natural modules; R=End(U)/⟨I⟩ with conjugation action. All vector spaces below are over F₂. The seventh-rung structure is
```
G₇ = Q × B × C₂³,     B=(R ⊕ (U⊗V)) ⋊ (G×J).
```

## The large factor B is complete

Its binary module is O₂(B), so any automorphism acts on the quotient G×J and must admit the corresponding module intertwiner. The two nonisomorphic simple factors cannot be exchanged. The [ATLAS records the single outer class for A₈≅G](https://brauer.maths.qmul.ac.uk/Atlas/alt/A8/) and [for L₃(2)≅J](https://brauer.maths.qmul.ac.uk/Atlas/lin/L32/); in these charts inverse transpose is outer, since natural and dual are inequivalent. For the first factor, the quotient representation has no U* submodule, neither in R nor in copies of U (verified below); for the second the same assertion follows from its restriction V⁴⊕1¹⁵. Thus both outers are excluded, even when attempted together: restriction to either simple factor already rules out the corresponding twist.

The equivariant maps of R have dimension one by the certificate; the same holds for U⊗V, commuting separately with G and J. There are no cross homomorphisms, since J acts trivially on R and has no fixed vectors or coinvariants on U⊗V. Consequently the group of invertible equivariant maps is trivial.

The same certificate gives dim Z¹(G,R)=15, all principal since R^G=0. A fixed class in R would give a scalar-valued conjugation defect, a homomorphism from the perfect G; hence it lifts to a fixed matrix, which is scalar. For R regarded as a G×J module, a cocycle on J is a homomorphism to a binary module on which J acts trivially and vanishes by perfectness. On U⊗V, the restriction to G is principal (the computed Z¹(G,U) dimension is 4). Subtract that principal cocycle; the remaining values on J lie in the G-fixed space, which is zero. These are all automorphisms after an inner adjustment on the quotient: the map on the binary module is equivariant and the image of the split quotient can differ only by a cocycle. Thus B is complete, and its center is trivial directly by the fixed-space calculation.

Its abelianization is C₂, given by trace on R: commutators from conjugation span the traceless matrices, by the elementary-matrix calculation in [Weil's sixth-rung note](https://github.com/eliottcassidy2000/math/blob/6af188bef3be5e6f6f557667338515ce9eea47f9/research/weil-ternary-wreath-sixth-ordinary-aut-rung.md#a-seventh-rung-obstruction-two-central-lines-split-off-again). The scalar matrix has trace zero and is already divided out. The tensor summand has no coinvariants, and both simple factors are perfect.

## Rung eight

Write D=Q×B. B is characteristic in D: the normal Heisenberg subgroup P=O₃(D) lies in Q, and its centralizer is C₃×B. The complement B to C₃ in that centralizer is unique since Hom(B,C₃)=0 (B_ab=C₂). Thus Q, the centralizer of B in D, is characteristic too, and D is complete. Also D_ab=C₂³.

The center of G₇ is precisely F₂³. Every automorphism induces an automorphism of the center and one of D; the only extra freedom is a homomorphism D→F₂³. Conversely all such choices work. Completeness of D makes its action on these homomorphisms trivial (inner maps act trivially on its abelianization). Consequently
```
G₈ = Q × B × L,      L=(V⊗W)⋊J,
```
where W=F₂³ is a trivial multiplicity space for J in L. The index relative to the seventh order is (2⁹·168)/2³=10,752. The group L is centerless: it has centerless quotient J and zero fixed subspace on the normal module. It has outer automorphisms mixing the three multiplicity copies, since conjugation by an element inducing the identity on J can only act trivially on the module. These extend to G₈, so the eighth rung is not complete.

## Rung nine

The natural module of J has dim Z¹(J,V)=4 and dim B¹(J,V)=3 by the 168-element check below. Choose a representative z of the unique nonzero cohomology class. Form E=V⊕F₂ as a vector space with the nonsplit J action
```
g·(v,t)=(gv+t z(g),t).
```
An automorphism of L cannot induce the graph outer on J (the natural module does not match its dual). After inner adjustment its choices are GL(W) on multiplicity and a cocycle with values in V⊗W. The principal cocycles and the extra cocycles z⊗w form a commuting elementary abelian subgroup, naturally E⊗W. Conjugation by inner g acts on it by the displayed module formula: conjugating the automorphism defined by z⊗w introduces the inner translation z(g)⊗w. Hence
```
Aut(L) = L' = (E⊗W) ⋊ (J×GL(W)).
```
This costs a factor 2³·168=1344 relative to L.

The group L' is complete. Its binary module is characteristic as O₂ and its quotient consists of two simple groups of order 168. The factor swap cannot lift: restriction of the module to the first factor is a sum of nonsplit E's, whereas restriction to the second is a sum of simple W's. A graph twist cannot lift on either factor: the first has composition factors V and 1 in E, and the second has only its natural factors W; twisting changes natural to dual, even if the other factor is twisted simultaneously. Thus the quotient action is inner. Also End_J(E)=F₂: an endomorphism acts by scalars on V and on the trivial quotient, they must agree since the extension is nonsplit, and the possible difference lies in Hom(1,V)=0. Together with the scalar commutant of W this says every invertible quotient-equivariant map is the identity. Finally the restriction of a cocycle to J has class in H¹(J,E)⊗W invariant under GL(W), hence has zero class (the latter acts only on W, which has no fixed vectors). Subtract a principal cocycle; the remaining restriction to GL(W) lies in (E⊗W)^J=0 since E is nonsplit and V^J=0. Thus all automorphisms are inner and the center is trivial.

There is no hidden factor mixing in passing from G₈ to G₉ or in checking completeness of G₉. The groups B,L,L' are directly indecomposable. A factor with trivial quotient modulo O₂ would be abelian and central in a direct product, hence trivial. Any competing splitting of the two-simple-factor quotient would force the two commutator subspaces on its binary module to be disjoint. For B both contain U⊗V; for L' the second equals E⊗W and the first is nonzero. L has simple quotient and needs no second-factor test. None can be isomorphic to a directly indecomposable factor of solvable Q, and B cannot be isomorphic to L or L'. In a centerless direct product, projecting an automorphism's factor images to any directly indecomposable factor gives commuting normal subgroups with trivial intersections and product equal to that factor. Therefore only isomorphic factors can be permuted. It follows that G₉=Q×B×L' is complete. The earlier noncomplete rungs have their centers or strict order increments exhibited in the pinned seventh-rung chain. In any case an earlier complete rung would preclude the strict increment 8→9.

## Exact certificates

For GL₄(2), start with [Hardy's certificate](https://github.com/eliottcassidy2000/math/blob/f60dbc11b44261b7845529d1ea4aff86b4d56bd2/research/hardy-ternary-wreath-seventh-ordinary-aut-rung.md#reproducible-exact-linear-certificate). After constructing the conjugation representation T, add its scalar quotient via R=T.slice(0,15).map(x=>x>>15 ? x^id : x), and include R in the returned representation object. The coefficient convention is to represent a coset by its unique matrix with bit 15 zero. Run hom on U,D,R and coc on U,R. The checked intertwiner matrix is the 3-by-3 identity and the cocycle results are (20160,4),(20160,15).

The following independent small replay supplies the GL₃(2) calculation. Its return-edge equations certify the cocycle dimension without guessing a presentation; both generators reach all 168 group elements.
```js

const id=0x111, dim=3;
const act=(m,v)=>{let r=0;for(let i=0;i<dim;i++)if(v>>i&1)r^=(m>>(dim*i))&7;return r;};
const mul=(m,n)=>[0,1,2].reduce((s,i)=>s|(act(m,(n>>(dim*i))&7)<<(dim*i)),0);
const tr=m=>{let r=0;for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(m>>(3*i+j)&1)r|=1<<(3*j+i);return r;};
const gen=[2|(4<<3)|(1<<6),id^8];
const mi=gen.map(m=>{for(let n=0;n<512;n++)if(mul(m,n)===id)return n;});
const reps=gen.map((m,i)=>({W:Array.from({length:3},(_,j)=>act(m,1<<j)),D:Array.from({length:3},(_,j)=>act(tr(mi[i]),1<<j))}));
function pivots(rows){const P=new Map();for(let r of rows){while(r){const j=31-Math.clz32(r);if(P.has(j))r^=P.get(j);else{P.set(j,r);break;}}}return P;}
function equations(){
 let d=new Map([[id,[0,0,0]]]),q=[id],rows=[];
 for(const k of q)for(let i=0;i<2;i++){
  const l=mul(gen[i],k), a=d.get(k), b=Array.from({length:3},(_,j)=>{let z=1<<(3*i+j);for(let h=0;h<3;h++)if(reps[i].W[h]>>j&1)z^=a[h];return z;});
  if(!d.has(l)){d.set(l,b);q.push(l);}else d.get(l).forEach((x,j)=>rows.push(x^b[j]));
 }
 return [q.length, 6-pivots(rows).size];
}
function hom(X,Y){let rows=[];for(const g of reps)for(let i=0;i<3;i++)for(let j=0;j<3;j++){let z=0;for(let k=0;k<3;k++)if(g[X][i]>>k&1)z^=1<<(3*k+j);for(let k=0;k<3;k++)if(g[Y][k]>>j&1)z^=1<<(3*i+k);rows.push(z);}return 9-pivots(rows).size;}

const [order,zdim]=equations();
if(order!==168||zdim!==4||hom("W","D")!==0||hom("W","W")!==1)throw Error("GL3 certificate");
```

The ninth order follows from 1,571,026,194,231,459,840 × 10,752 × 1,344. The nonprincipal class of the three-dimensional natural module is genuinely needed: dropping it would both undercount the ninth rung and incorrectly allow swapping its two quotient factors.
