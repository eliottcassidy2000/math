# Four Pollock pairing menus still fail with variable small offsets

Let T(n)=n(n+1)(n+2)/6 for n≥0. A **menu** fixes two integer-valued functions d(m),e(m) of the first center m; it may choose the two nonnegative pair deviations a,b subject to a≤m and b≤m+d(m). Its targets have the form
```
T(m−a)+T(m+a)+T(m+d−b)+T(m+d+b)+T(m+e).
```
Terms must have nonnegative indices. Menus may vary discontinuously with m. The offsets are fixed functions for the menu, not free extra choices at a given center or choices made anew for a target.

**Result.** If at most four menus obey |d(m)|,|e(m)|≤m/200 except at o(Y) of the centers m≤Y, their union has upper density below 0.992. In particular offsets can be unbounded and even grow linearly at a small rate, but four such menus still cannot prove Pollock. More quantitatively, any four menus covering all sufficiently large targets must have Ω(X^(1/3)) exceptional menu–center pairs below O(X^(1/3)) to cover targets up to X.

This extends [Euler's fixed-offset volume bound](https://github.com/eliottcassidy2000/each-problem/blob/465b83ecf73b8abf68a1a3f0bd2ea3b5157bc2a3/pollock/euler-staggered-bounded-density-barrier.md), following [Hadamard's congruence-surjective adjacent-center chart](https://github.com/eliottcassidy2000/math/blob/ed888b3a1cd7729daacb860530076570173e77db/05-knowledge/results/hadamard_pollock_pair_center_stagger_20261212.md). The obstruction is actual height, not any congruence.

## Enlarge each regular center to a common chamber

For δ=1/200, put r=1−δ and s=1+δ. At a regular center the two other centers m+d and m+e are at least rm and the second pair has b≤sm. Using T(n)≥n³/6 and the exact symmetric-pair identity, the target is bounded below by
```
r³[(5/6)m³+m a²+m(b/s)²].
```
Indeed the baseline sums to at least r³(5/6)m³; the two quadratic coefficients are m+1 and m+d+1, both at least rm. The displayed weaker coefficients are r³m and r³m/s². Together with a≤m and b≤sm this admits every regular triple into one fixed chamber after scaling by X^(1/3).

Dropping the requirement that the center is regular only enlarges the count. As in Euler's proof, boundary-measure-zero Riemann sums count triples in this chamber with main term s r^(−3) C X, where
```
C = (1/3) integral_[0,1]² 1/(5/6+x²+y²) dx dy.
```
Here b/s rescales one coordinate and contributes the factor s, and the common scaling of all three coordinates by 1/r contributes r^(−3). The use of a,b≥0 does not lose any outputs, because either sign only exchanges two terms.

The lower-left rectangle sum on a 64×64 grid bounds C above since the integrand decreases in each variable. Rounding each summand up to a millionth gives the exact upper numerator 2985652495 over 3·64²·10^6. In particular 4s r^(−3)C<124/125=0.992. This certificate is entirely rational:
```js
const M=64n,U=1000000n;
let sum=0n;
for(let i=0n;i<M;i++)for(let j=0n;j<M;j++){
 const n=6n*M*M*U,d=5n*M*M+6n*(i*i+j*j);
 sum+=(n+d-1n)/d;
}
if(sum!==2985652495n)throw Error("upper sum");
if(125n*4n*201n*200n**2n*sum>=124n*199n**3n*3n*M*M*U)
 throw Error("density bound");
```

## The exceptional centers must be numerous to compensate

For N≤X, each paired center is O(X^(1/3)): the pair alone contributes at least twice the tetrahedral number at its center. Each exceptional first center thus provides O(X^(2/3)) triples, uniformly in the chosen offsets, since a and b are each bounded by their paired center. Consequently o(X^(1/3)) exceptional menu–center pairs contribute o(X) targets. Conversely, compensating for the fixed positive gap in the regular-chamber count requires Ω(X^(1/3)) exceptional pairs within that height range. Merely making exceptional offsets large at a sparse sequence of centers does not address the obstruction.

This is an upper bound on distinct targets obtained by counting triples, not a claim of their exact density or a restriction on unrestricted five-term representations.
