# A basis-free exterior test for the codimension-four Hodge defect

2026-12-10. For conic products over a smooth projective complex surface, the [stable Brauer profile](hodge_brauer_span_stable_profile_rank_four_conics_20261210.md) compares abstract defect groups and gives opposing index tests in one chosen basis. In codimension four one can put the **actual space of relations** in an exterior power and combine index tests from all bases at once.

Let \(K=\mathbb C(S)\), let \(B\subset\operatorname{Br}(S)[2]\) be the generated Brauer space of rank \(r\ge4\), and choose a conic basis subproduct \(X_B\). For each subspace \(V\le B\), write \(Y_V\) for any product of generic conics on a basis of \(V\). Every nonzero such class has a degree-two representative over \(K\) by surface period–index. A representative need not extend over the original base to use the generic operations below. Different basis products for \(V\) have stably isomorphic function fields over \(K\), by appending the other basis and taking successive projective bundles. Thus the common splitting index \(I(V)\), and the index tests over \(K(Y_V)\), depend only on the subspace. Purely transcendental extension preserves index, by specialization of zero cycles or rational places.

## Marked relation space

The fiber Hodge lattice for the chosen independent conic basis in codimension four is \(2\bigoplus_{|T|=4}\mathbb Z x_T\), where the split conic hyperplane coordinates satisfy \(x_i^2=0\). This is the [Brauer derivative criterion](https://github.com/eliottcassidy2000/math/commit/ba142cad6709f3f2574278489b8933315af79b98). The zero-fiber Hodge classes are algebraic. The [codimension-four exponent theorem](hodge_codimension_four_sharp_quaternion_counterexample_20261210.md) implies that \(4x_T\) is algebraic for every \(T\). Hence the defect of the basis product is canonically modeled by
\[
                  D^4(X_B)\cong \Lambda^4_{\mathbb F_2}B/A_B,
\]
where \(A_B\) is the reduction of the generic algebraic fiber lattice after division by 2, sending the monomial \(x_T\) to the wedge of its four Brauer labels. Restriction from the surface product to the generic Chow group is onto by taking closures, so this computes the algebraic fiber term on the original product.

Here is why the word *canonically* is justified. Replace the Brauer basis by labels \(\beta_j=\sum_i m_{ij}\alpha_i\), choose integer lifts of the entries \(m_{ij}\), and append conics with split fiber coordinates \(y_j\) for the \(\beta_j\). The appended product is a tower of projective bundles over the old generic product. Take its algebraic relative classes \(\xi_j\) to have split fiber terms
\[
                  \xi_j=y_j-\sum_i m_{ij}x_i.
\]
Such a line bundle on each appended conic product exists: its proposed multidegree has zero Brauer obstruction. Equivalently the projective-bundle generator can be adjusted by an algebraic line on the base, using the relative Picard obstruction exact sequence. The [Chow projective-bundle formula](https://stacks.math.columbia.edu/tag/02TV) makes extraction of the constant coefficient in the \(\xi_j\) an algebraic operation. Over the split field that extraction on a polynomial in the \(y_j\) is precisely substitution \(y_j\mapsto\sum_i m_{ij}x_i\). Modulo 2, the squarefree algebra is the exterior algebra (commutation signs disappear). Thus algebraic relations in the new coordinates transport by the exterior action of the change-of-basis matrix. Applying the reverse operation gives equality, since the transformations are inverse modulo 2. All of this uses even Hodge fiber coefficients reduced modulo 4, not an identification of the chosen Chow rings integrally.

## All-subspace sandwich

Define \(G\subset\Lambda^4B\) as the span of \(\bigwedge^4 W\) over all rank-four subspaces \(W\) with \(I(W)=2\). Define \(F\subset\Lambda^{r-4}B\) as the span of \(\bigwedge^{r-4}U\) for all dimension-\(r-4\) subspaces \(U\) such that
\[
                     4\mid \operatorname{ind}(Y_B\otimes K(Y_U)).
\]
In the pairing into \(\Lambda^rB\simeq\mathbb F_2\),
\[
                        G\ ⊆\ A_B\ ⊆\ F^\perp.
\]
For the first inclusion extend a basis of \(W\) to a basis of \(B\) and pull back a zero cycle of degree two. For the second choose a complement \(W\) of \(U\) and take the basis adapted to that splitting. Pushing a codimension-four cycle to \(Y_U\) reads its \(x_W\) coefficient. This is the degree of a zero cycle over \(K(Y_U)\) on the complementary factor, divisible by four under the hypothesis (the \(U\) factors are split over this field). Dividing by two and reducing gives zero. In exterior coordinates this readout is the pairing with \(\bigwedge^{r-4}U\), independently of the chosen complement.

In particular,
\[
           \dim F\ \le\ \dim D^4(X_B)\ \le\ \binom r4-\dim G.
\]
If the comparison bounds match, the full elementary defect is determined, with the canonically marked quotient by \(G=F^\perp\). Every linked four-space must meet every tested \(U\) nontrivially, since a complementary pair would pair to 1.

For **rank five**, identify \(\Lambda^4B\) with \(B^*\) by the unique nonzero volume form over \(\mathbb F_2\). Then the upper bound subtracts the rank of the normals of *all* linked hyperplanes; the lower bound is the rank of the lines over whose conic function fields the index remains divisible by four. For instance four independent linked normals and one surviving line force exactly one \(\mathbb Z/2\). For rank six the lower tests become actual Plücker vectors of planes, analogous to the earlier simple-row tests, but here over \(\mathbb F_2\) and warranted by splitting indices, not by a tame-inertia assumption. These are criteria, not a claim that the sandwich always closes or that a particular higher-rank arithmetic configuration exists. Extra conics outside a chosen basis give the already established projective-bundle shifts.

## Finite linear algebra replay

This checks the squarefree exterior substitution on a rank-six shear and all normal/line pairings at rank five. It does not replace the geometric argument or evaluate splitting indices.

```js
// A rank-six basis change: prove the squarefree substitution is the exterior action.
const parity=x=>{let b=0;while(x){b^=1;x&=x-1;}return b;};
const all=Array.from({length:64},(_,i)=>i);
const quad=all.filter(i=>{let t=0;for(let b=i;b;b&=b-1)t++;return t===4;});
function wedges(rows){
 let S=new Set([0]);
 for(const r of rows){const T=new Set();for(const a of S)for(let b=1;b<64;b*=2)if((r&b)&&!(a&b)){
  const c=a|b;if(T.has(c))T.delete(c);else T.add(c);
 } S=T;}
 return S;
}
for(const v of quad){
 const i=all.filter(j=>j>0&&!(j&(j-1))&&(j&v));
 // Shear x_4 -> x_4+x_5, leaving all other x_j fixed.
 const s=wedges(i.map(j=>j===8?24:j));
 const t=wedges(i);
 if((v&8)&&!(v&16))t.add((v^8)|16);
 if(JSON.stringify([...s].sort())!==JSON.stringify([...t].sort()))throw Error(v);
}
// At rank five every 4-space is a hyperplane and its wedge pairs with u by its normal.
function independent(A){const S=new Set([0]);for(const x of A){if(S.has(x))return false;
 for(const v of [...S])S.add(v^x);}return true;}
function pairs(W,u){return wedges(W.concat([u])).has(31)?1:0;}
for(let b=1;b<32;b++){
 const W=[];for(let v=1;v<32;v++)if(!parity(b&v)&&independent(W.concat([v])))W.push(v);
 if(W.length!==4)throw Error(b);
 for(let u=0;u<32;u++)if(pairs(W,u)!==parity(b&u))throw Error([b,u]);
}
console.log("15 rank-six shear columns and 992 rank-five hyperplane/line pairings.");
```
