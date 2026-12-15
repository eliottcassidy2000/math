# Exact angular changes confined to a whole low-order layer

The [order-p supported seam](https://github.com/eliottcassidy2000/math/blob/6aab287230dac60997f7d25727eef57e201fa9b7/research/scalar-angular-order-p-supported-seam.md) extends to *any* truncation level h. Keep the row-weighted convention: rows of X are character marks and columns are element marks; reciprocal rows are then element marks. Let B=∏C_(p^a_i), B_h=B/p^hB, n=log_p|B| and n_h=log_p|B_h|. Let E_h be the submodule of character output vectors supported on orders ≤p^h. These are precisely the character marks of B_h. Denote the angular matrix on that quotient by X_h.

For each quotient element mark v let d(v) be its order exponent and e(v) the least order exponent of any lift of its marked generator to B. Then
```
im X ∩ E_h = X_h diag_v[p^(n−n_h−e(v)+d(v))] Z_p^P,
```
in the actual low-order output coordinates. The exponents are nonnegative. This is an intersection at exact support, not the usual reduction of X modulo p^h.

Apply the reciprocal matrix Y to z supported on E_h. Its row at a lift of order p^e is the quotient reciprocal row Y_h at the same mark times p^(e−d), up to a Teichmüller unit if a different generator is used. A lift of the zero element reads zero. Requiring Yz divisible by p^(n−1) thus gives one condition per quotient mark, at its *least* e: (Y_h z)(v) must be divisible by p^(n−1−e(v)+d(v)). Invert Y_h by Y_h X_h=p^(n_h−1) to obtain the formula. Coordinatewise minimal lifts keep each nonzero coordinate's valuation and set every zero coordinate to zero. They give e(v)−d(v)≤max_i(a_i−h)_+≤n−n_h.

**Balanced case.** For B=(C_(p^b))^r, h≤b, every nonzero quotient mark has e(v)−d(v)=b−h. The *entire* exact-support layer is therefore p^((r−1)(b−h)) times the angular quotient image. This is also the digit price of the [equivariant quotient lift](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7290c2ef5ff209cf5bcd317d2b010b2fefa555d2/notes/scalar-angular-quotient-equivariant-lift-price.md), obtained here from the inverse-image condition. It applies to nonprimitive as well as primitive marks.

**Unequal depths.** For B=C_(p^a)×C_(p^b) and b≤h≤a, the exponent is zero when a nonzero long coordinate has order at least the short coordinate's order. If the long coordinate is nonzero but shorter by g order digits, the exponent is min(a−h,g); if the long coordinate is zero, the exponent is a−h. Hence the isolated-layer lattice depends on directed comparison of the two orders and not only total order. For a=4,b=h=2 the three weights 0,1,2 all occur.

The following replay independently compares least-lift orders against the closed formula. It is not a claim about the projective Lean lift.

```js
const assert=x=>{if(!x)throw Error("bad layer test")};
const ord=(x,p,a)=>{while(a&&x%p===0){x/=p;a--}return a};
const vectors=(p,A)=>Array.from({length:p**A.reduce((s,v)=>s+v,0)},(_,i)=>A.map(a=>{const n=p**a,x=i%n;i=(i-x)/n;return x;}));
let trials=0;
for(const [p,A,h] of [[3,[3,2],2],[3,[4,2],2],[3,[3,3],2],[5,[3,2,1],2]]){
const B=A.map(a=>Math.min(a,h)),N=A.reduce((a,b)=>a+b,0),q=B.reduce((a,b)=>a+b,0);
const least=new Map();
for(const x of vectors(p,A)){
 const y=x.map((v,i)=>v%p**B[i]),key=y.join(),e=Math.max(...x.map((v,i)=>ord(v,p,A[i])));
 if(!y.some(Boolean))continue;
 least.set(key,Math.min(e,least.get(key)??Infinity));
}
for(const y of vectors(p,B))if(y.some(Boolean)){
 const d=Math.max(...y.map((v,i)=>ord(v,p,B[i]))),e=Math.max(...y.map((v,i)=>v?ord(v,p,A[i]):0));
 assert(e===least.get(y.join())&&N-q-e+d>=0);
 if(A.every(a=>a===A[0]))assert(N-q-e+d===(A.length-1)*(A[0]-h));
 trials++;
}
}
console.log(trials+" least-lift checks");
```
