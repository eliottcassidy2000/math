# K2,5 has no integral bond-unit charge over a cubic field

Over the real seventh-cyclotomic cubic F₄₉, the [K3,4 unit bank](https://github.com/eliottcassidy2000/math/blob/2ea2c7936a3ae01f8d8a02ac01220dfe17a571a5/research/k33-k34-sharp-cubic-bond-units-one-frobenius-exception.md) cannot be replaced by a bank on K2,5, despite the same seven vertices. In fact **no number field of degree at most three works for K2,5**. The exclusion in F₄₉ uses the complete integral exceptional-unit menu, not a search cut off by height.

## From bond units to one exact menu

Normalize one of the two hub charges to 1 by multiplying all charges by its inverse, and choose the other hub as root. Let b₁,…,b₅ be the leaf charges. Each leaf is a singleton bond, and every set consisting of the first hub and any selection of leaves is a bond shore (including all leaves, because the other hub is then alone). Thus the condition is exactly
```
b_i is a unit for each i,
1 + sum(b_i for i in J) is a unit for every J ⊆ {1,…,5}.
```
Conversely these are all the required bonds after balancing the root. The complete single-leaf menu is the negative of the exceptional-unit set.

For F₄₉ write t³+t²−2t−1=0. [Lu, Corollary 1.2](https://arxiv.org/html/2612.01250v1#S1) gives exactly 42 exceptional units, using Komatsu's enumeration. The short norm verifier below finds 42 distinct candidates; hence no size bound on a hypothetical solution is assumed. The last six no longer appear in a small box: for example the candidate 1233−305t−549t² has a much larger coefficient than the other 36. The large candidates each have no compatible second choice, so they change the one-leaf count but not the later counts.

After normalization, the numbers of unordered extendible prefixes (multisets allowed) by leaf count are
```
leaf count    0   1    2    3   4  5
menu count    1  42  216  220  54  0
```
Here “extendible” means passing all tests at the indicated leaf count, not necessarily admitting another leaf. The replay prints one direct four-leaf witness; existence at 4 also follows by contraction from the earlier K3,4 model.

## Other degrees at most three

Contracting an edge sums its endpoint charges and restricts to the surviving bonds, so K2,5 would give C4. On C4 the four cyclic prefix sums must have unit differences: every nonempty proper interval is a bond. Thus the field needs Lenstra constant at least four. The quadratic and cubic cases of [Lu's Theorem 1.4, proof](https://arxiv.org/html/2612.01250v1#S6) reduce this to Q(√5), F₋₂₃, and F₄₉. In the golden field the residue at 2 is F₄, which already rules out a scalar K2,5 by [Euler's bipartite scalar cutoff](https://github.com/eliottcassidy2000/math/blob/7b5b3d0c3ffa482a3757add883de43d226f401d9/research/graphic-charge-bipartite-odd-prime-scalar-and-plateau.md), whose threshold is number of vertices ≤ residue characteristic. In F₋₂₃ the plastic polynomial t³−t−1 has the simple root 2 modulo 5, giving an F₅ residue, again too small for a seven-vertex complete bipartite graph. The F₄₉ computation above closes the remaining case. This proves an arithmetic lower bound of four on the number-field degree, without claiming that a quartic works.

## Exact replay (JavaScript)

```js
function N(x,y,z){
 const a=z,b=x+2*z,c=y-z,d=c,e=a+2*c,f=b-c;
 return x*(b*f-c*e)-a*(y*f-z*e)+d*(y*c-z*b);
}
const ok=v=>Math.abs(N(...v))===1;
const add=(v,w)=>v.map((x,i)=>x+w[i]);
const U=[1,0,0], V=[];
const check=v=>{if(ok(v)&&ok(add(U,v)))V.push(v);};
for(let a=-20;a<=20;a++)
 for(let b=-20;b<=20;b++)
  for(let c=-20;c<=20;c++)check([a,b,c]);
for(const v of [[1233,-305,-549],[-170,-244,305],[196,549,244],
                [-197,-549,-244],[169,244,-305],[-1234,305,549]])check(v);
if(V.length!==42||new Set(V.map(String)).size!==42)throw Error("menu");
const C=Array(6).fill(0), W=[]; let example=null;
function visit(j,S){
 C[W.length]++;
 if(W.length===4&&!example)example=W.map(i=>V[i]);
 if(W.length===5)return;
 for(let i=j;i<V.length;i++){
  const T=S.map(s=>add(s,V[i]));
  if(T.every(t=>ok(add(U,t)))){
   W.push(i);visit(i,S.concat(T));W.pop();
  }
 }
}
visit(0,[[0,0,0]]);
if(String(C)!=="1,42,216,220,54,0")throw Error("census");
console.log(example);
```

The [golden signed bond classification](https://github.com/eliottcassidy2000/math/blob/3db2409ba1884e2dc81142aa5f2e6ab69cbdc94a/research/golden-quadratic-signed-bond-block-classification.md) supplies the graph-to-unit-menu idea. The [discriminant-725 unit-difference census](https://github.com/eliottcassidy2000/math/blob/d9b4a13ca66fd6b41e82349c8a2013ec7fdc2356/research/lenstra-discriminant-725-exact-ten-and-affine-packs.md) suggests certifying a reconstructed menu by a published completeness count. [Cyclotomic K5 and K6](https://github.com/eliottcassidy2000/math/blob/682098d1421195bb6dc184045bb5e2b7512840e6/research/complete-graph-cyclotomic-mononomial-k5-k6.md) distinguishes a failure of one monomial encoding from this exclusion of *every* assignment in a field.
