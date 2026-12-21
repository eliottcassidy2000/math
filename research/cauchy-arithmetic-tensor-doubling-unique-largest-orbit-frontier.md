# Doubling uniquely gives the largest two-mark mass-two frontier

This resolves the extremal question raised by the independent frontiers of [Riemann](https://github.com/eliottcassidy2000/math/blob/1e1a01137d28a0f2b6b9d4bbae046dfbec69f958/research/riemann-arithmetic-tensor-two-orbit-leakage-linear-frontier.md) and [Euclid](https://github.com/eliottcassidy2000/math/blob/bf690ea40e3e8ae3510782d962581052570a7e55/research/euclid-arithmetic-tensor-unbounded-two-orbit-unsupported-frontier.md). Let p=4k+3>=7 be prime, m=(p−1)/2=2k+1. Use the two quadratic-residue orbits (choose a generator of the quadratic residues, not necessarily 2). Omit one character in each orbit. Up to multiplying the split distance by a unit, the omitted indices have absolute ratio t, taken modulo sign. Swapping the two marks replaces t by its inverse. 

**Theorem.** The number of distinct nondominated split mass-two budget pairs is at most (p+1)/4. Equality holds precisely for t=±2 or t=±2⁻¹. So the familiar doubling choice is not just an example of a long frontier; it is extremal among all ways of omitting these two reads.

**Proof.** As in the previous notes, each full orbit has budget m log 2; omission subtracts the increasing function C(u)=−log cos(πu/p) of the unsigned index. Thus the frontier consists of the coordinatewise maximal points (x,||tx||), 1≤x≤m. The ordinate is a permutation. Sorted by increasing x, the record points have decreasing y. The first point has ordinate m and abscissa x₀=||t⁻¹m||; the last has abscissa m and ordinate y₀=||tm||. The total Manhattan length of the record chain is 2m−x₀−y₀.

Suppose t is not ±1, ±2, or ±2⁻¹. Write a step as dx=u, −dy=v, both positive. If u+v<4 then (u,v) is one of (1,1),(1,2),(2,1). If the two residues agree in sign, their congruence would give tu≡±v, excluded by the choice of t. If the signs differ, the sum of the two positive ordinates is congruent to ±tu. Among the two opposite nonzero representatives in 1,…,p−1, only one has the parity of v. This determines the sum, so together with their difference v it determines the two ordinates and hence the step uniquely. Therefore there is at most one short step of each kind, saving at most 2+1+1=4 units relative to length four per step. If R is the number of records,
```
4(R−1) ≤ 2m−x₀−y₀+4.
```
Since x₀,y₀≥2, R≤k+1. For equality the inequality forces x₀+y₀≤6. Because 2m≡−1, we have t≡±2y₀ and t⁻¹≡±2x₀, so p divides 4x₀y₀±1. The unordered possibilities (2,2), (2,3), (2,4), (3,3) leave only the primes 7,11,23,31 under p≥7, p≡3 mod 4. At 7 there is no new ratio (the (3,3) case gives t=±1). At 11 the ratios up to sign are 3 and 4 and give 2 records each; at 23 ratios 4 and 6 give 4 each; at 31 ratios 4 and 8 give 5 each. None ties doubling.

For t=±1 there is only one record. For t=±2 the exact records are x=k+1,…,m, where y=p−2x: before that interval the first point dominates everything. Inverting the ratio swaps coordinates, preserving the count. This proves the classification.

```js
const abs=(a,p)=>{const r=((a%p)+p)%p;return Math.min(r,p-r)};
function count(p,t){
  let y=0,r=0;
  for(let x=(p-1)/2;x;x--){
    const z=abs(t*x,p);
    if(z>y){y=z;r++}
  }
  return r;
}
for(const [p,tests] of [[11,[[3,2],[4,2]]],[23,[[4,4],[6,4]]],[31,[[4,5],[8,5]]]])
  for(const [t,r] of tests) if(count(p,t)!==r) throw Error([p,t]);
for(let p=7;p<1000;p+=4) {
  let ok=true;
  for(let d=2;d*d<=p;d++) if(p%d===0) ok=false;
  if(!ok) continue;
  for(let t=1;t<=(p-1)/2;t++){
    let r=count(p,t);
    if(r>(p+1)/4||(r===(p+1)/4)!==(t===2||abs(2*t,p)===1))
      throw Error([p,t,r]);
  }
}
```

This sharpens the [unsupported budget family](https://github.com/eliottcassidy2000/math/blob/2f0114eb04e423725d75d8de18e3f8c876369bfe/research/cauchy-arithmetic-tensor-index-two-exact-leakage-frontier.md) by varying the placement of the omitted pair. The signed short steps are a concrete instance of the [marked-halves distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): opposite signs retain a sum, not the difference visible to same-sign transport. The [old wing-table marked first crossing](https://github.com/eliottcassidy2000/math/blob/2dc1d96702eca8e0ec4f410a42c924de44a90010/research/collatz-shared-square-joins-sharp-31-32-pell-witness.md) is a separate arithmetic example of why retaining the exact first frontier can matter. No Collatz or Gilbreath bound follows. In particular, the [all-mass seven-clock theorem](https://github.com/eliottcassidy2000/math/blob/e368af5fc44ac310f65f83c41317b34dd1ebdbcb/research/weil-seven-clock-orbit-pareto-all-masses.md) is not extended here to larger p: this counts split mass-two corners only. 

## Quantitative extension: a long frontier forces a short modular ratio

[Riemann independently obtained the same extremal classification](https://github.com/eliottcassidy2000/math/blob/7a77337864cefe2beae4564de91ecf3228a4433d/research/riemann-arithmetic-tensor-doubling-maximal-two-orbit-frontier.md). The step argument also gives a quantitative inverse theorem. For an integer L≥2, suppose no positive u,v with u+v<L have tu≡±v mod p. Then
```
L(R−1) ≤ (2m−x₀−y₀) + binom(L,3).
```
For each short opposite-sign step, the same parity argument allows at most one occurrence of its ordered (u,v). Its saving is L−u−v, and summing over positive u,v gives binom(L,3). This proves the bound without any assumption that the shorter admissible step directions are independent.

Consequences:

1. Fix ε>0 and choose L=ceil(2/ε). For sufficiently large p (depending only on ε), any ratio with at least εp budget corners must be congruent to ±v/u for positive u,v with u+v<L. Otherwise the bound is at most p/L+O(L²)<εp. There are only O(ε⁻²) possible signed labels in this list, independent of p. This is a necessary stencil, not a claim that every listed ratio has a large frontier.
2. Taking L=floor(p^(1/3)), all but O(p^(2/3)) signed ratios have R=O(p^(2/3)): there are fewer than L² ordered pairs in the forbidden stencil even before identifying comonotone pairs. In particular a uniformly chosen ratio has this bound with probability 1−O(p^(−1/3)).

These statements concern a single two-atom split; [Hardy's triangle construction](https://github.com/eliottcassidy2000/math/blob/f4e330cdea6ac61d0b9b1e21e67cddff877d0239/research/hardy-arithmetic-tensor-five-orbit-leakage-forces-triangle.md) and [the three-way Mersenne budget obstruction](https://github.com/eliottcassidy2000/math/blob/0eb2f497063ba2f46c0240a23bd4b63f17df6103/research/gauss-arithmetic-tensor-three-orbit-budget-obstruction.md) explain why it does not replace a higher-arity feasibility test.
