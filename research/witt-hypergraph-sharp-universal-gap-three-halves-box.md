# Sharp gap above the square-zero box at every arity

Consider any nonempty k-uniform family of products of named square-zero generators over a field K of characteristic two, with k≥2. To keep all these products nonzero in a quotient, either dimension 2^k suffices, or **at least 3·2^(k−1)** dimensions are necessary. This strengthens the [module gap of 2k−2 spare dimensions](https://github.com/eliottcassidy2000/abstract-structures/blob/fd697a6920e0a68d140aa8fb4be29b2253083b20/abstract-concepts/witt-hypergraph-no-three-dimensions-above-box.md). Over F₂ the new bound is sharp for every k≥3, by suspending the [Paley(7) two-shore family](https://github.com/eliottcassidy2000/abstract-structures/blob/3db5ad7e803d832dc84e00f0b58d2431c1f1a786/abstract-concepts/paley-two-fano-shores-shared-witt-collision-quotient.md).

## From any filtered quotient to a system of top forms

Let J be its maximal ideal and suppose dim A<3·2^(k−1). Every member of J squares to zero. A surviving (k+1)-fold product would embed the (k+1)-generator box: any nonzero ideal in that box contains its socle, the full product. Therefore J^(k+1)=0, since dim A<2^(k+1). Set V=J/J². The marked k-products come from the alternating map ∧^k V→J^k; it is onto because J^(k+1)=0. Denote the resulting dual subspace of ∧^k V* by W.

For each j let D_j(W)⊂∧^j V* be the span of all contractions of W by k−j vectors. Then
\[
 \dim A\ge\sum_{j=0}^k\dim D_j(W).
\]
Indeed every contracted form factors through \(\bigwedge^j V\to J^j/J^{j+1}\); errors of higher order vanish after multiplying by the complementary factors. Thus this measures every degree of the filtration, even if the quotient was not graded.

## A nondecomposable top form already forces the gap

For any nonzero nondecomposable k-form omega in W, select basis coordinates \(x_1,\ldots,x_k\) of a nonzero coefficient, scale it to one, and denote the remaining coordinates by y's. Eliminate terms having exactly one y by replacing the x's with x's plus linear combinations of y's: the single-y part of the volume product can match each such coefficient independently. After this change there is a smallest positive y-degree l≥2, since omega is not decomposable.

Choose a nonzero monomial at degree l in the y's and kill all other y coordinates (equivalently restrict the form to the corresponding subspace). The result is
\[
 x_1\cdots x_k + (y_1\cdots y_l)\,\eta(x), \qquad \deg\eta=k-l,
\]
up to a nonzero scalar later absorbed into a y. Choose a monomial of eta with nonzero coefficient. Give the k−l coordinates of that monomial weight zero and all other x's and the retained y's weight one. Scaling each variable by its corresponding power of a formal parameter and dividing by the common factor of order l specializes to just the chosen term and the original volume term. Thus the limit is a common (k−l)-fold wedge times the sum of two disjoint l-volumes. These restrictions and specializations cannot increase any contraction rank: restriction composes the contraction matrix with restriction maps, while a nonzero minor at the special fiber stays nonzero over the Laurent series field. In particular no assumption that K is infinite is needed.

For the sum of the disjoint l-volumes the two outer contraction ranks are one, and the j-th rank for 0<j<l is 2 binom(l,j): each pure block is separately accessible by contraction in its own legs. The common wedge multiplies the total by 2^(k−l). To see this, choose contractions in the common block and in the disjoint blocks separately; the resulting tensor components split by surviving degree in the common block, with every basis monomial in that block accessible. The total is therefore
\[
 2^{k-l}(2^{l+1}-2)\ \ge\ 3\cdot2^{k-1}.
\]

## Multiple decomposable outputs force the same gap

If W contains no nondecomposable form but has dimension at least two, choose two independent decomposable forms. Their supporting k-spaces A_1,A_2⊂V* intersect in dimension at most k−1. Their contractions include both \(\bigwedge^j A_1\) and \(\bigwedge^j A_2\), whose intersection is \(\bigwedge^j(A_1\cap A_2)\) by a common adapted basis. Summing the ranks gives at least \(2^{k+1}-2^{k-1}=3\cdot2^{k-1}\).

Thus below the gap W is one-dimensional and its nonzero form is decomposable. Send each named generator to its coordinates on that k-dimensional support in the k-box; all marked determinants remain nonzero. One marked k-set spans, so this is a quotient onto the full box.

## Sharpness by adjoining common axes

For k≥3, add k−3 fresh named vertices to every triangle of the binary Paley(7) two-shore family. Any k-box representation would have these common vectors independent; modding out their span would give a 3-box representation of the original triangles, which is impossible. Conversely tensor a 12-dimensional Paley register with a (k−3)-box, assigning fresh names to its generators. This keeps every suspended product in dimension \(12\cdot2^{k-3}=3\cdot2^{k-1}\).

Examples of the first possible budget above the box are 12, 24, 48, 96 at arities 3, 4, 5, 6. The extension is not a transfer of the tournament orientation: the retained hyperedges are the named triangle products. Nor does this select a quotient for the arithmetic witness.

## Equality with only decomposable outputs: filtered rigidity

The argument also classifies the sharp quotients in the case when **every nonzero** member of W is decomposable. At dimension 3·2^(k−1), the multiple-output case forces W to have dimension two (equality in degree k) and its two supporting spaces to meet in dimension k−1 (equality in the rank sum). Equality in degree one leaves exactly k+1 named linear directions after a change of basis. The contraction spaces force the associated graded to be the square-zero box on k+1 variables modulo uv, where u and v are the two unshared axes. Indeed the quotient by uv has precisely the joint contraction dimensions in every degree, and its surviving monomials pair against one or both of the displayed top forms. Thus it accounts for every graded relation.

This stratum is filtered-rigid. In the actual quotient choose lifts of the two axes and the k−1 common variables, with uv initially in J³. Suppose uv first survives in degree d≥3. Its leading term in the graded glued box is killed by both u and v: multiply the relation by either lift and use the exact square-zero relations. A common-only degree-d monomial is not killed by u or v (if no such monomial exists, the conclusion is automatic). Therefore the leading term has the form uP+vQ, with P,Q of degree d−1 in the common variables. Replacing v by v−P and u by u−Q kills it at that degree, since \(2d-2\ge d+1\). Iteration kills uv entirely, without changing any linear image. Squares still vanish, so the resulting map from the graded glued presentation is a surjection of equal-dimensional algebras. This extends the [filtered glued-box calculation at k=3](https://github.com/eliottcassidy2000/math/blob/a0a9e7464b0c04acd899eb9ad00f4150ac2c297e/research/paley-seven-filtered-rigidity-and-labelled-optimum-count.md). It does not assert rigidity of every sharp quotient with a nondecomposable top form.

## Finite replay for the limiting forms

For every 2≤l≤k≤7, verify all graded contraction ranks of the two-term form exactly over F₂, independently of the dimension argument.
~~~js
const C=(n,k)=>{let x=1;for(let j=1;j<=k;j++)x=x*(n-j+1)/j;return k<0||k>n?0:x;};
function choose(n,k,start=0){
 if(!k)return [0];const s=[];for(let i=start;i<=n-k;i++)for(const v of choose(n,k-1,i+1))s.push(v|(1<<i));return s;
}
function rank(rows){
 const a=new Map();
 for(let r of rows)while(r){
  const low=r&(-r);if(a.has(low))r^=a.get(low);else{a.set(low,r);break;}
 }
 return a.size;
}
let checks=0;
for(let k=2;k<=7;k++)for(let l=2;l<=k;l++){
 const n=k+l,A=(1<<k)-1,B=((1<<(k-l))-1)|(((1<<l)-1)<<k);
 let total=0;
 for(let j=0;j<=k;j++){
  const row=choose(n,j),cols=new Map(choose(n,k-j).map((x,i)=>[x,1n<<BigInt(i)]));
  const m=row.map(x=>(x&A)===x?cols.get(A^x):0n).map((v,i)=>v^(((row[i]&B)===row[i])?cols.get(B^row[i]):0n));
  const a=rank(m);total+=a;
  if(a!==Array.from({length:l+1},(_,r)=>C(k-l,j-r)*(r===0||r===l?1:2*C(l,r))).reduce((x,y)=>x+y,0))throw Error("graded rank");
  checks++;
 }
 if(total!==2**(k-l)*(2**(l+1)-2))throw Error("total");
}
console.log(checks);~~~
