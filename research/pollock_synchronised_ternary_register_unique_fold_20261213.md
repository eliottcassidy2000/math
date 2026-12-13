# A unique ternary fold for synchronized tetrahedral and octahedral marks

Let T(n)=n(n+1)(n+2)/6 and O(n)=(2n³+n)/3, the tetrahedral and octahedral numbers. The [Pollock simplex atlas](https://github.com/eliottcassidy2000/math/blob/4bc940cf989e677dad6a0f71942af9b70dc98052/05-knowledge/results/simplex_tournament_mod18_20261205/MIXED-SIMPLEX-BASES.md) distinguishes individual rails from shared-index constraints. The [marked denominator and phase principle](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/residue-tree-precision) asks which next digits become locked. Here the ternary mark has three tetrahedral inverse branches, but the octahedral reading separates only two of them at one exact fold.

**Theorem.** For every r≥1 there are exactly 3^(r+1)−3 pairs (T(n), O(n)) modulo 3^r, ranging over positive n. For t modulo 3^r there are three possible o except when 16t+5≡0 mod 3^(r−1), in which case there are exactly two. In Z₃, two distinct tetrahedral inverse branches have the same octahedral mark if and only if t=−5/16; the third always remains distinct.

**Proof.** On each initial digit a∈{0,1,2}, T(3u+a) is a polynomial over Z₃, congruent to u or u+1 mod 3 with derivative 1 mod 3. Hence it is a bijective isometry in u by digit lifting. For each t∈Z₃ let x₀,x₁,x₂ be the three inverse values, with the indicated initial digits. Since O(n)−4T(n)=−2n²−n, this difference reads 0,0,2 mod 3 in the three branches. Only branches 0 and 1 can merge. Set b=x₀+x₁≡1 mod 3. Equality of T at x₀,x₁, after dividing their difference (which is a unit), gives x₀x₁=b²+3b+2. Substitution in either T gives
```
6t=−(b+3)(b+2)(b+1),  or  t=−T(b+1).
```
For b₀=−1/2 this right side is −T(1/2)=−5/16. Both b+1 and b₀+1 are 2 mod 3. The branch isometry therefore gives v₃(b+1/2)=1+v₃(t+5/16), with infinite valuations allowed. But
```
O(x₀)−O(x₁)=−(x₀−x₁)(2b+1),
```
so their octahedral separation has exactly that valuation. This proves the fold and the count. Both readings modulo 3^r depend only on n modulo 3^(r+1); each index class admits positive representatives. The claim is about joint local residues at one common index, not about representing arbitrary positive integers with five tetrahedra or seven octahedra. Marginal surjectivity does not imply either conjecture.

Verify at finite precision:
```js
for(let r=1;r<=7;r++){
 const q=3**r,P=Array.from({length:q},()=>new Set());
 for(let n=0;n<3*q;n++)P[n*(n+1)*(n+2)/6%q].add((2*n**3+n)/3%q);
 for(let t=0;t<q;t++)if(P[t].size!==((16*t+5)%(q/3)===0?2:3))throw Error([r,t]);
}
```
