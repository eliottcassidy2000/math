# Paley(7) has two different optimal graded Witt registers

[The two-Fano-shore theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/3db5ad7e803d832dc84e00f0b58d2431c1f1a786/abstract-concepts/paley-two-fano-shores-shared-witt-collision-quotient.md) finds a sharp 12-dimensional binary quotient preserving all fourteen cyclic triples of Paley(7), built by gluing two 8-boxes over a common 4-box. The sharp dimension does not determine the ring. In fact, up to **unmarked graded isomorphism**, there are exactly two possible associated graded rings of optimal quotients, with radical Hilbert functions
```
(1,4,5,2)   and   (1,5,5,1).
```
The second is a graded Gorenstein algebra with a single cubic output. The assertion does not classify assignments of the named vertices or filtered lifts within either type.

## All possible profiles

Use the notation v=dim J/J², e=dim J²/J³, w=dim J³ from the source. J⁴ vanishes also in dimension 12: a surviving fourfold radical product would inject a 16-dimensional square-zero box. Thus (v,e,w) sum to 11, all marked cubic products are determined by the degree-one vertex images, and all contractions of the output 3-forms lie in E*.

If w=1, contraction rank three is the already excluded binary Fano-labelling case, and four is impossible. So v≥5 and e≥5, forcing (5,5,1). If w≥2, then v≥4 and e≥5: if e≤4, every nonzero scalar 3-form has contraction rank at most four and hence exactly three. Two independent such volume forms have contraction spans of dimension three intersecting in at most a line, as shown in the source, contradicting e≤4. Therefore the only second profile is (4,5,2).

In either profile E* is exactly the combined span of contractions of the 3-forms. The 3-form system then determines degree-two and degree-three multiplication: the quadratic relations are its common contraction kernel in Λ²V, and the cubic relations its kernel in Λ³V. No positive-degree terms beyond three survive.

## Type (1,5,5,1): one scalar cubic output suffices

Take degree-one variables x,y,z,u,v and the scalar alternating form ω=x*∧(y*∧z*+u*∧v*). Start with the five-variable square-zero algebra and quotient by the annihilator of the functional that reads ω in degree three and zero in other degrees. The graded pieces in degrees 0 and 3 have dimension one; in degrees 1 and 2 they both have dimension five because the contraction map of ω has rank five. This makes a 12-dimensional quotient.

In variable order x,y,z,u,v assign the seven vertices the linear masks
```
(1,2,3,4,13,21,6).
```
Every cyclic triple evaluates to 1 under ω; the replay below checks all fourteen. The assigned vectors span the degree-one space, so the map from the seven labelled square-zero generators is onto. Any essential rank-five scalar 3-form in five variables is equivalent to this one: fix a volume form to identify it with a bivector. An alternating bivector has rank two or four when nonzero. Rank two would give a decomposable 3-form supported on three variables. Rank four is unique up to basis, giving precisely the displayed form. The degree-three pairing between degrees one and two is perfect, so the algebra has one-dimensional socle.

## Type (1,4,5,2): the glued boxes

In four variables a volume form identifies the two-dimensional output-dual system W* with a two-plane in the degree-one space (up to the determinant twist). GL(4,2) is transitive on two-planes, so there is only one graded multiplication type. Choosing the output forms x*∧y*∧z* and x*∧y*∧w* gives exactly the source's quotient by zw (and the squares). Its marked assignment is already explicit in the source. The socle is two-dimensional. This is not isomorphic to the scalar-cubic type.

```js
const P=[1,2,3,4,13,21,6], bit=(n,i)=>(n>>i)&1;
const s=(x,y)=>(bit(x,1)*bit(y,2))^(bit(x,2)*bit(y,1))^(bit(x,3)*bit(y,4))^(bit(x,4)*bit(y,3));
const w=(x,y,z)=>(bit(x,0)*s(y,z))^(bit(y,0)*s(x,z))^(bit(z,0)*s(x,y));
const f=(i,j)=>[1,2,4].includes((j-i+7)%7);
const T=[];
for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)for(let c=b+1;c<7;c++)
 if(f(a,b)===f(b,c)&&f(b,c)===f(c,a))T.push([a,b,c]);
if(T.length!==14||T.some(t=>w(...t.map(i=>P[i]))!==1))throw Error("marked cubic");
const span=new Set([0]);for(const x of P)for(const y of [...span])span.add(x^y);
if(span.size!==32)throw Error("not onto");
```

Compare [the marked Klein/Fano dictionary](https://github.com/eliottcassidy2000/math/blob/bfabba66c8cb5d43c2741370985de5245307d173/research/first-42-three-flat-tiling-quotients-and-Paley-flags.md): the two Fano shores may be preserved either by two projected reads or by one symplectic cubic on a larger linear piece. The budget equality hides a genuine difference in multiplication; it does not select an arithmetic comparison.
