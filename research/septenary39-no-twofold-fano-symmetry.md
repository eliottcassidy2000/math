# An attaining septenary Fano bank cannot have twofold symmetry either

The prescribed [balanced width-39 transport](https://github.com/eliottcassidy2000/math/blob/8215b881750260ae694d7c17425a836d2c0a2b73/research/septenary-balanced39-simple-deficit-and-alternating-rectangles.md) admits no unweighted solution invariant under **any Fano involution**. This is independent of the prior [sevenfold exclusion](https://github.com/eliottcassidy2000/math/blob/1db2d4f5a515978269d1e2396577fea938b693fd/research/septenary-balanced39-no-singer-sevenfold-symmetry.md) and the [fractional support gap](https://github.com/eliottcassidy2000/math/blob/cec58bbb62a278b1c0ed1be8b668d510103e352b/research/septenary39-five-orbit-fractional-support-no-two-orbit-repair.md). One marked cell already certifies failure. The full width-39 question remains open.

In characteristic two an involution is I+N with N²=0 and rank one in dimension three. Choose a basis adapted to its image and kernel; this shows all nonidentity involutions are conjugate. Test the map g which exchanges the first two coordinate axes. It acts on both shores by the involution (1 2)(5 6) in bit-vector notation. On permutations the dual action is then f↦g f g. The transport cell from {3,4,7} to {1,2,3} is invariant and has required mass one. Both are Fano lines; the target line contains the normal 3 of the source line, so it is not among the surplus images. Any two-element orbit of permutations that contributes to this cell contributes twice, and cannot be used. No fixed permutation contributes: commuting with g cannot send a triple of fixed points to a set containing the nonfixed points 1 and 2. The exact unit demand is impossible.

There are 12 such fixed unit cells with pointwise-fixed shore opposite a shore with a two-cycle: 6 invariant triples having exactly one exchanged pair and one fixed point and containing the relevant normal on the target side, counted over both directions with the corresponding source restricted to the fixed triple. The replay below verifies the complete set and the unit-demand obstruction rather than requiring a classification of other fixed cells.

```js
// Use V, T, desired, perms, cells, idx and ID from the linked sevenfold replay,
// stopping before its orbit enumeration.
const g2=[2,1,3,4,6,5,7];
const apply2=p=>g2.map(x=>g2[p[x-1]-1]);
const banned=new Set();
for(const p of perms){
 const q=apply2(p),A=cells(p),B=cells(q);
 if(p.join()===q.join()||!A.some(i=>desired[i]===1&&B.includes(i)))
  for(const i of A)banned.add(i);
}
const absent=Array.from(desired,(_,i)=>i).filter(i=>!banned.has(i));
const c=35*ID.get(idx([3,4,7]))+ID.get(idx([1,2,3]));
if(absent.length!==12||!absent.includes(c)||absent.some(i=>desired[i]!==1))throw Error("involution cells");
```

By Cauchy's theorem any finite symmetry subgroup of even order contains an involution. Since the Fano automorphism group has order 168, and order seven is excluded as well, an attaining bank's symmetry subgroup has order one or three. The order-three case is not settled here.
