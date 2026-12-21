# The ninth ordinary rung is the first complete rung

The ordinary automorphism tower of the unmarked nine-vertex ternary wreath tournament, with the order-81 seed at rung zero, **first becomes complete at rung nine**. Its terminal order is **22,702,409,372,666,225,932,369,920**. The [eighth rung](erdos-ternary-wreath-eighth-rung-first-centerless.md) is the first centerless rung, and is not complete.

## Separate the remaining factor

Use G8=K×J×D0, with K and J complete from the eighth-rung proof. Put B=GL3(F2), let V,W be copies of its natural three-dimensional space, and write D0=(V⊗W)⋊B with B acting only on V. The second B, acting on W, is denoted B' once it appears.

All three factors are characteristic in G8:

1. Under any automorphism of G8, the projection of the solvable normal factor K into J×D0 lies inside the elementary abelian module there (the module quotient is a product of nonabelian simple groups). The projection of the complementary factor surjects onto that simple quotient and commutes with the image of K. The module has no invariant vectors, so the projection of K is trivial. Thus K is characteristic; its centralizer is J×D0.
2. Inside J×D0 let M be its characteristic largest normal 2-subgroup, the sum of the two elementary abelian modules. In its simple quotient the unique order-20,160 factor A=GL4(F2) is characteristic. Its action on M is intrinsic, and C=[A,M] lies in the J module and contains the entire 4-by-3 natural tensor summand from J. The quotient action of A×B on this tensor summand is faithful. Hence the centralizer of C in J×D0 is exactly the J module times D0. Its derived subgroup is D0: D0 is perfect because B is perfect and its natural copies have zero coinvariants. This gives D0 as a characteristic group and then J as its centralizer.

## One last derivation register

Write E0=Z¹(B,V), the space of functions d with d(gh)=d(g)+g·d(h). The six-bit exact replay below gives dimension four. Its principal subspace V has dimension three. The inner B action on E0 is
```
(a·d)(g)=a d(a⁻¹ga)=d(g)+(g−1)d(a).
```
This induces the trivial action on E0/V, and E0 has no B-fixed vectors: invariance would force each d(a)∈V^B=0. Thus the extension 0→V→E0→F2→0 is nonsplit, and [B,E0]=V. Every B-equivariant endomorphism preserves this V and acts by a scalar on V and on the quotient. The scalars must agree, since otherwise the endomorphism or its complement would give a retraction onto V. After subtracting that scalar, the map would factor from the trivial quotient into V^B=0. Hence End_B(E0)=F2.

The module of D0 is characteristic as O₂(D0). A compatible quotient automorphism of B must be inner: even after arbitrary changes in the copies, its twisted natural representation must be equivalent to the natural representation (a nonzero block intertwiner between two irreducible natural modules is invertible). Since every invertible linear map on V lies in B, it induces an inner automorphism. The equivariant units left on V⊗W are exactly GL(W). The derivation space is E0⊗W. Therefore
```
D1 = Aut(D0) = (E0⊗W) ⋊ (B×B').
```

## Why D1 is complete

Put E=E0⊗W. Its characteristic subgroup O₂(D1)=E distinguishes the two simple quotient factors: [B,E]=V⊗W is proper, whereas [B',E]=E. Thus they cannot be interchanged. The action on E/[B,E]=W forces any quotient automorphism of B' to be inner. Remove it. On [B,E], the remaining basis change commutes with B' and is thus of the form T⊗1; this forces the quotient action of B also to be inner. Remove it too. The remaining equivariant action on E is trivial because the B' commutant reduces it to a unit in End_B(E0)=F2.

Finally a cocycle on B×B' restricts on B to a B'-invariant cohomology class (conjugation by its value at b' accounts for the principal difference). The space H¹(B,E)=H¹(B,E0)⊗W has no B'-invariants, so subtract a principal cocycle to kill the restriction to B. The values on B' must now lie in E^B=0, so the cocycle is zero. There are no outer automorphisms of D1. It is centerless since the quotient is centerless and the module has no fixed vectors.

At rung nine we have G9=K×J×D1. The same characteristic-factor argument applies: the K projection is tested against a quotient with no solvable normal factor, and the commutator test with the unique A in the quotient gives the characteristic D1 as the derived subgroup of the centralizer (D1 is perfect since [B',E]=E). Thus the direct product is complete. Its order is the eighth-rung order times 2³·168. Earlier rungs through seven had nonzero center, and rung eight had an outer automorphism, so this is the first complete rung rather than just one complete rung.

## Exact six-bit replay

The equations assert equal cocycle values on repeated arrivals at vertices of the directed generator Cayley graph. The two standard matrices generate the full 168-element group, which is checked by the replay itself.
```js

const I=273,S=98,T=I^8,gs=[S,T];
function app(A,v){let r=0;for(let i=0;i<3;i++)if(v>>i&1)r^=A>>(3*i)&7;return r}
function mul(A,B){let r=0;for(let i=0;i<3;i++)r|=app(A,B>>(3*i)&7)<<(3*i);return r}
const dd=new Map([[I,[0,0,0]]]),Q=[I],eq=[];
for(let k=0;k<Q.length;k++){
 let a=Q[k],u=dd.get(a);
 for(let j=0;j<2;j++){
  let v=u.slice(),b=mul(a,gs[j]);
  for(let i=0;i<3;i++)for(let l=0;l<3;l++)if(app(a,1<<i)>>l&1)v[l]^=1<<(3*j+i);
  if(dd.has(b)){let w=dd.get(b);for(let l=0;l<3;l++)eq.push(w[l]^v[l])}else{Q.push(b);dd.set(b,v)}
 }
}
function dot(a,b){a&=b;let p=0;while(a){a&=a-1;p^=1}return p}
let cc=[];for(let a=0;a<64;a++)if(eq.every(e=>!dot(e,a)))cc.push(a);
if(Q.length!==168 || cc.join()!=="0,3,5,6,8,11,13,14,32,35,37,38,40,43,45,46")throw Error("cocycle census");
```
