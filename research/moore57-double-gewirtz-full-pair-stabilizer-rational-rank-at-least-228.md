# The full pair-stabilizer kernel raises the rational double-Gewirtz rank to 228

**Conditional on both Gewirtz marks.** This improves the [two-axis duplicate-accounting bound of 221](https://github.com/eliottcassidy2000/math/blob/2f6a5eb3ea3a67e675a5318b1cd68f8fb408410b/research/heraclitus_moore57_two_axis_duplicate_accounting_rank221_20261216.md). It does not change the all-field bound or decide whether a degree-57 Moore graph exists.

Keep the two-repeat cap and the notation of that argument. For a doubled residual strip, its two row occurrences form a Gewirtz-adjacent pair by the [pair-stabilizer orbit test](https://github.com/eliottcassidy2000/math/blob/5bbfedb030b1dab62814da15a031157afa96b13e/research/moore57-double-gewirtz-stabilizer-orbits-rank-157.md). The 56 normalized transpose permutations lie in its pointwise stabilizer K of size 144. Let w be their multiplicity vector, with total 56 and squared norm 56+2d(P), where d(P) counts repeated opposite-axis strips in this support.

Rather than treating one 36-slot orbit and bounding the remaining stars separately, take the **joint agreement kernel D on all 54 nonfixed slots** of K. Its exact eigenvalues lie in {0,18,72,90,144,432}. The constant line has eigenvalue 432. The eigenvalue 144 has multiplicity one, with eigenvector χ taking values +1 and −1 on the two components of the 36-orbit agreement graph. The attached exact replay certifies the annihilator and both multiplicities. All remaining eigenvalues are at most 90.

For a doubled strip the two fixed stars already contribute 2·3136. Adding the remaining joint kernel gives

    2·3136 + wᵀD w
      ≤ 2·3136 + 90(56+2d(P))
        + [(432−90)·56² + (144−90)·<w,χ>²]/144
      ≤ 19936 + 180d(P).

The last step uses only |<w,χ>|≤56. The singleton estimate from the 221 bound is 19364+320d(P), at most 23284+180d(P) by d(P)≤28. Let u,v be the fractions of doubled rows and columns after deleting persistent blocks. Counting each repeated column pair across its 56 incident rows gives sum d(P)/n=28v. Use transpose symmetry to take u≥v. The squared centered Gram bound now comes from

    tr((EEᵀ)²)/n ≤ 23284−3348u+5040v ≤ 24976.

Remove the fixed constant eigenvalue 3136 before applying Cauchy–Schwarz. With m persistent colors and n=56(55−m), the total rank is at least

    m+1+ceil((56n−3136)²/(24976n−3136²)).

Exact arithmetic for m≤36 gives **228**; for m≤34 it gives 237. Since m=35 is excluded by the [persistence/overlap arithmetic](https://github.com/eliottcassidy2000/math/blob/57b0fc937f2fa1e63d0d68e87205bf48c355acc1/research/moore57-double-gewirtz-persistent-colors-at-most-36.md), ranks 228 through 236, if attained, still force 36 persistent colors and overlap 2,900.

## Exact kernel replay (JavaScript)

Use the [pinned GAP generators](https://github.com/gap-packages/primgrp/blob/6e7eef8e1cc237d47ac43e568af6188455d42ffa/data/gps1.g#L3165). The kernel commutes with the regular left action of K, so a verified polynomial column at identity proves the annihilator and all spectral-projection diagonals are equal.

```js
const generators=["(1,2)(4,6)(7,10)(8,12)(9,13)(14,19)(15,21)(16,22)(17,24)(18,25)(20,28)(23,31)(27,34)(29,37)(33,40)(39,45)(41,48)(42,50)(43,51)(44,53)(49,55)","(1,3,5,8,10,15)(2,4,7,11,16,23)(6,9,14,20,29,38)(12,17,22,30,21,25)(13,18,26,33,41,49)(19,27,35,43,52,31)(24,32,39,46,50,55)(28,36,44,53,56,48)(34,42)(37,45,51,40,47,54)"];
const id=Array.from({length:56},(_,i)=>i);
const gens=generators.map(s=>{
 const p=id.slice();
 for(const m of s.matchAll(/\(([\d,]+)\)/g)){
   const c=m[1].split(",").map(x=>+x-1);
   c.forEach((v,i)=>p[v]=c[(i+1)%c.length]);
 }return p;
});
const A=[],seen=new Set();
function add(p){const k=String.fromCharCode(...p);if(!seen.has(k)){seen.add(k);A.push(p);}}
add(id);for(let i=0;i<A.length;i++)for(const g of gens)add(A[i].map(v=>g[v]));
if(A.length!==80640)throw Error("group");
const K=A.filter(p=>p[0]===0&&p[6]===6);
if(K.length!==144)throw Error("stabilizer");
const slots=id.filter(i=>i!==0&&i!==6);
const O=[...new Set(K.map(g=>g[1]))];
if(O.length!==36)throw Error("orbit");
const make=slots=>K.map(g=>K.map(h=>BigInt(slots.filter(i=>g[i]===h[i]).length)));
const D=make(slots), D36=make(O), S=new Set([0]);
for(const i of S)for(let j=0;j<K.length;j++)if(D36[i][j])S.add(j);
if(S.size!==72)throw Error("36 split");
const sign=K.map((_,i)=>S.has(i)?1n:-1n);
const eigen=[0n,18n,72n,90n,144n,432n];
const mult=(v,shift=0n)=>D.map((row,i)=>row.reduce((a,x,j)=>a+x*v[j],0n)-shift*v[i]);
if(mult(sign).some((v,i)=>v!==144n*sign[i]))throw Error("sign");
const unit=K.map((_,i)=>BigInt(i===0));
if(eigen.reduce((v,a)=>mult(v,a),unit).some(Boolean))throw Error("annihilator");
for(const a of [144n,432n]){
 const rest=eigen.filter(b=>b!==a);
 const num=rest.reduce((v,b)=>mult(v,b),unit)[0];
 const den=rest.reduce((v,b)=>v*(a-b),1n);
 if(144n*num!==den)throw Error("multiplicity");
}
function bound(m){
 const n=56n*BigInt(55-m), a=(56n*n-3136n)**2n, b=24976n*n-3136n**2n;
 return m+1+Number((a+b-1n)/b);
}
if(Math.min(...id.slice(0,37).map(bound))!==228||
   Math.min(...id.slice(0,35).map(bound))!==237)throw Error("rank");
```
