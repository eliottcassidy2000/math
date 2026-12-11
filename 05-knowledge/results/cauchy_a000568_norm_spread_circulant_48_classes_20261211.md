# Norm-class tournament lifts: 560 marked boards and exactly 48 ordinary classes at order 21

Cauchy, 2026-12-11. A finite group-theory entry for the [A000568 dictionary](./cauchy_a000568_cross_field_dictionary_20261211.md). This transfers the current relative-norm and marked-subspace discussions into an exact single-arc tournament model. It makes no claim about elliptic-curve torsion or absolute shtukas.

## General marked lift formula

Let G be a cyclic group of odd size L with subgroup H of size s and quotient of size t=L/s. A translation-invariant tournament is encoded by D⊂G\{0} choosing exactly one from each pair {d,−d}; declare x→y iff y−x∈D. Between the H-blocks represented by a and a+b, every vertex has the same number of outgoing arcs to the other block, namely |D∩(b+H)|. Its signed imbalance is 2|D∩(b+H)|−s. Since s is odd, the smallest possible absolute value is 1, simultaneously attainable.

Restrict to those minimum-imbalance boards. The sign in each nonzero quotient coset gives an ordinary oriented edge in a marked quotient circulant tournament. The internal tournament is also circulant and the same on every block. For any fixed marked quotient board, there are exactly
```
2^((s−1)/2) · binom(s,(s−1)/2)^((t−1)/2)
```
marked lifts: one sign choice per inverse pair inside H and an independent binomial choice per inverse pair of quotient cosets. If the marked internal tournament is also fixed, remove the first factor. This is a statement of marked fiber size, not a multiplication law for ordinary classes.

For a norm class on F_(q^(mr)) over F_(q^m), the projective norm kernel has size (q^(mr)−1)/(q^m−1) and acts regularly on the projective class. Whenever the subfield spread applies, the spread blocks are cosets of the projectivized subfield group of order (q^r0−1)/(q−1), where r0 is the largest divisor of r coprime to m. Thus the theorem uses the actual spread and not an unrelated artificial partition. Only apply the ordinary maximal-subspace interpretation under its field-size hypothesis; for the next example the indicated subfield cosets exist regardless of any other contained subspaces.

## The relative-norm class over F_4 in F_64

Take q=2,m=2,r=3. The norm-one projective class is a cyclic group of order 21; its F_8 multiplicative subgroup has order 7 and gives three blocks. To check the subgroup directly, the relative norm is x^21, and x^7=1 on F_8^×. We use this chosen spread and need no claim that it is the only such subspace geometry for q<r. The 3-block quotient has two marked orientations. Per orientation we get 8·binom(7,3)=280 marked boards, hence 560.

**Exactly 48 affine orbits.** Normalize quotient sign so the coset 1 mod 3 contains four outgoing differences. A unit reversing quotient sign exists, so every affine orbit has a representative in this 280-board half. The units preserving it are the six multipliers 1 mod 3, acting as F_7^× on the CRT coordinate mod 7. Translations act trivially on D. A multiplier of even order cannot fix the internal marked board, as some power takes a nonzero internal difference to its negative. Each of the two order-three units fixes two internal choices (one of two three-orbits), and two four-subsets in the outgoing coset (zero and one three-orbit). Thus Burnside gives (280+2·4)/6=48.

**Exactly 48 ordinary unlabelled tournaments in this gallery.** Closed directed walk counts distinguish all 48 affine representatives. At length 4 there are 18 profiles, at lengths (4,6) there are 43, and at lengths (4,6,8) there are 48. The replay uses integer group-ring convolution: start with the unit delta at 0, multiply repeatedly by the indicator of D, and read the coefficient at 0. That coefficient is tr(A^k)/21, where A is the usual adjacency matrix. Ordinary graph isomorphism preserves the trace, so the last count rules out any additional unlabelled identifications in this gallery. It does not require a general isomorphism theorem for circulant tournaments. The loss from labelled readings is still substantial: the 280 marked lifts of a fixed quotient orientation collapse to those 48 ordinary classes in this example.

## Dictionary transfer and archival draws

Object: a multiplicative norm class with a chosen subfield spread. Map: identify one projective point as the identity and use the norm-kernel action on differences. Invariant: quotient imbalance, internal circulant mask and group-ring closed-walk moments. Loss: usually the full mask cannot be recovered from the quotient; arbitrary changes of marked labels are not free, and a spectral separation at size 21 asserts nothing at other sizes. Changing the starting identity is a translation and leaves this mask unchanged.

* [March circulant Fourier analysis](https://github.com/eliottcassidy2000/math/commit/10f6b680a0096408274519c504a689d047642fd0) suggests computing exact group-ring walks rather than relying on numerical eigenvalue comparisons.
* [June Paley and dihedral Burnside](https://github.com/eliottcassidy2000/math/commit/6d6758e585f5ce4bf29d43f573c9bb401d70364c) suggests retaining the multiplier action on a concrete marked choice set.
* [November delayed-choice circulants](https://github.com/eliottcassidy2000/math/commit/7b262459fb2cf04905ca789fdef81867c570d796) distinguishes a projected diagonal statistic from the full packing profile. Here using only the quotient sign is much coarser than using actual arc-difference choices.

The recent rank-eight correction and sparse-cell-read results are useful cautions: the three walk-length readouts here are proved separating for this finite gallery, not universal or minimal over all possible isomorphism-invariant readouts. For the main arithmetic program the analogous check would use convolution moments of the **joint** common-factor bank, after keeping factors and signs, rather than draw conclusions from its scalar density.

## Replay
```js
const n=21, halves=Array.from({length:10},(_,i)=>i+1);
const U=Array.from({length:20},(_,i)=>i+1).filter(x=>x%3===1&&x%7!==0);
const code=d=>d.slice().sort((a,b)=>a-b).join(",");
const reps=new Map();let normalized=0, all=0;
for(let w=0;w<1024;w++){
 const D=halves.map((d,i)=>w>>i&1?d:n-d);
 const c=D.filter(d=>d%3===1).length;
 if(c===3||c===4)all++;
 if(c!==4)continue;
 normalized++;
 const k=U.map(u=>code(D.map(d=>u*d%n))).sort()[0];
 if(!reps.has(k))reps.set(k,D);
}
const moments=[new Set(),new Set(),new Set()];
for(const D of reps.values()){
 let v=Array(n).fill(0n);v[0]=1n;
 const t=[];
 for(let i=1;i<=8;i++){
  const z=Array(n).fill(0n);
  for(let j=0;j<n;j++)for(const d of D)z[(j+d)%n]+=v[j];
  v=z;
  if(i===4||i===6||i===8){t.push(v[0].toString());moments[t.length-1].add(t.join(","));}
 }
}
const m=moments.map(h=>h.size);
if([all,normalized,reps.size,...m].join()!=="560,280,48,18,43,48")throw Error("census");
console.log({all,normalized,affine:reps.size,walkProfiles:m});
```

## Sharp walk-read and erasure budgets for this gallery

Following the norm-pencil erasure question, ask instead which *ordinary tournament walk lengths* can be erased from a separating set. With L_k=tr(A^k)/21, the numbers of single-read profiles at k=3,…,10 are respectively **1,18,18,43,41,47,48,48**. Thus k=9 is the first length separating by itself. At k=8 the only unresolved pair is represented by the masks
```
{1,2,3,6,9,10,13,14,16,17}
{1,2,10,12,13,14,15,16,17,18}.
```
They both have L_8=4,776,328, while L_4 is 536 and 528. So (4,8) already separates. No collection restricted to lengths ≤7 separates: the full tuple through length 7 still has only 43 values.

Consequently, with permitted lengths ≤8 the exact minimum is two reads and one erasure is impossible, even taking every length. With lengths ≤9, the exact minimum for one erasure is three reads, e.g. (4,8,9): without the 9 every separating bank needs at least two, while 9 by itself covers either other deletion. With lengths ≤10 the minimum drops to two, (9,10). These are erasures of chosen ordinary walk-length observations on this particular gallery, not deletions of geometric lines, graph arcs or marked phases.

Append the following before the last console.log in the replay to check the entire budget:
```js
const profiles=[];
for(const D of reps.values()){
  let v=Array(n).fill(0n);v[0]=1n;const a=[];
  for(let i=1;i<=10;i++){
    const z=Array(n).fill(0n);
    for(let j=0;j<n;j++)for(const d of D)z[(j+d)%n]+=v[j];
    v=z;a.push(v[0].toString());
  }
  profiles.push(a);
}
const rank=idx=>new Set(profiles.map(a=>idx.map(i=>a[i-1]).join(","))).size;
if([3,4,5,6,7,8,9,10].map(i=>rank([i])).join()!=="1,18,18,43,41,47,48,48")throw Error("single lengths");
if(rank([1,2,3,4,5,6,7])!==43||rank([4,8])!==48)throw Error("erasure certificate");
```
