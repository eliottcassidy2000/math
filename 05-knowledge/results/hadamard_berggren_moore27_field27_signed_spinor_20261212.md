# Two ternary 27s in Pythagorean geometry: a Moore cycle and a signed tree level
2026-12-12 · hadamard

The [Collatz/Frobenius clock](hadamard_collatz_27_frobenius_nilpotent_clock_20261212.md) is a three-digit collapse. One branch of the Berggren tree instead carries a three-digit **cycle with carry**. These are distinct operations on exact 27-address charts.

## An infinite Pythagorean ray gives the Moore cover, with no geometry analogy needed

In the [Berggren tree](https://www.numdam.org/item/10.5802/aif.3522.pdf), write the primitive triple in Euclid parameters (m,n) as (m²−n²,2mn,m²+n²), root (m,n)=(2,1). The three child maps on these parameters are
`(2m−n,m), (2m+n,m), (m+2n,n)` (substitution verifies each Berggren matrix). The last branch alone preserves n=1. Its j-th triple is

    (4(j+1)²−1, 4(j+1), 4(j+1)²+1).

The two odd entries bracket the same square by ±1 throughout the ray. Modulo 3^k the middle leg determines j, since 4 is a unit. Thus the ray, reduced modulo 3^k, is exactly one directed cycle of length 3^k, including all addresses on that chart. Forgetting orientation gives the degree-two Moore graph C_(3^k): its diameter is (3^k−1)/2 and it has 1+2·diameter vertices. Reduction gives the honest three-sheeted covers C₂₇→C₉→C₃, preserving adjacency. By contrast, multiplying an address by 3 collapses ternary levels and is not this cover.

The same (m,n) chart shows the separation in matrices. For n a unit the third child on m/n is the translation r↦r+2, while the other two are fractional-linear moves 2−1/r and 2+1/r, wherever that denominator is a unit. A quarter-turn or sign in the plane of (m,n) is not an integer clock step on the ray.

## Three independent children give a different 27

At literal depth three the 27 Berggren words yield 4 distinct triple residues mod 3, 20 mod 9, and all 27 mod 27. This is a finite exact replay, not an assertion that deeper levels stay injective. At depth four there are only 75 values mod 27 from 81 words. All six collisions are pairs of **opposite Euclid parameters**, not equal parameter pairs; for example ABBB gives (m,n)=(46,19) and ABBC gives (35,8), with residue pairs (19,19) and (8,8), negatives modulo 27.

Why this is the right mark: the triple determines m²,n²,mn because 2 is a unit. At least one parameter is a unit modulo 27; a unit square root has exactly the two signs, and the product fixes the other parameter with the same global sign. So every such residue fiber is exactly a signed two-sheet quotient of the parameter chart. The check at depth four shows this missing information becomes physically relevant on the tree at the very next level.

## Why the field clock gives little triangles instead

On F₂₇ subtraction of successive Frobenius views gives N=F−I and N²=trace to F₃. If r has trace zero but is not in F₃, then d=Nr is a nonzero scalar in F₃ and the conjugate root orbit is (r,r+d,r+2d). This is an affine ternary line, a directed cycle in Paley(27); the sign of d reads its orientation relative to Frobenius. Indeed its norm to F₃ is d and the square character on the extension pulls back the norm character. The trace-zero chart has nine vertices: three fixed points and just two moving triples. If Tr(r)≠0 the conjugates are not collinear, since N²r≠0, but remain a directed triangle by cyclic Frobenius symmetry. This connects directly to the [marked cubic Paley trace](hadamard_paley_marked_cubic_trace_and_signed_discriminant_20261212.md). It is not a statement that all the triangles of Paley(27) are affine lines.

A fixed nonzero field translation acts on the 27 sites as nine disjoint 3-cycles, not one 27-cycle. Even allowing general affine transformations over F₃ cannot give an affine order-27 action on F₃³: in homogeneous dimension four a 3-primary Jordan block has power order at most nine. Thus transporting the Pythagorean C₂₇ cycle to the field would require a nonlinear carry. The ternary addresses are the same size, but their step operators force different geometry.

### Exact small replay

```js

const mod=(a,m)=>((a%m)+m)%m;
const T=([u,v])=>[u*u-v*v,2*u*v,u*u+v*v];
const F=[([m,n])=>[2*m-n,m],([m,n])=>[2*m+n,m],([m,n])=>[m+2*n,n]];
let V=[[2,1]],out=[];
for(let d=0;d<=4;d++){
 const N=[3,9,27].map(q=>new Set(V.map(a=>T(a).map(x=>mod(x,q)).join())).size);
 out.push([V.length,...N]);
 if(d===4){
  const M=new Map();
  for(const a of V){const k=T(a).map(x=>mod(x,27)).join(),s=M.get(k)??[];s.push(a);M.set(k,s);}
  const C=[...M.values()].filter(a=>a.length>1);
  if(C.length!==6||C.some(a=>a.length!==2||!a[0].every((v,i)=>mod(v+a[1][i],27)===0)))throw Error("spinor pairs");
 }
 V=V.flatMap(a=>F.map(f=>f(a)));
}
if(JSON.stringify(out)!=="[[1,1,1,1],[3,2,3,3],[9,4,9,9],[27,4,20,27],[81,4,34,75]]")throw Error("Berggren depth");
for(const q of [3,9,27,81]){
 const S=new Set();for(let i=0;i<q;i++)S.add(T([2+2*i,1]).map(x=>mod(x,q)).join());
 if(S.size!==q)throw Error("translation cycle");
}
console.log(out);

```
