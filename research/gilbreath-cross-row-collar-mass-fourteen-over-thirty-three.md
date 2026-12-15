# Cross-row parity raises the collar mass to 14/33 of P²

The [per-row Pascal hole budget](https://github.com/eliottcassidy2000/math/blob/3f7e3f8014945b62d763b84488023fa9c52d698b/research/gilbreath-terminal-collar-pascal-holes-and-quadratic-mass.md) is sharp as a shape test in one row. Consecutive rows cannot attain their minima independently. Track the parity of the **multiplicity in every named residue**, not just whether it occurs. That gives a new deterministic mass bound.

Use the same setup for a hypothetical first failure at a sufficiently late depth: certified dyadic width P, last black depth s, last wall parity ε, terminal addresses starting at c. Let K=1+(s mod P) and C=P−K. The corrected terminal words (flip each row's last bit by ε) are successive differences of the same marked Newton polynomial, restricted to consecutive prefixes, hence each later word is the forward XOR of the preceding one.

In the first K rows the compulsory low columns are u=0,…,K−e−1. In the last C rows **every** clipped column is compulsory, with widths C,C−1,…,1. Within either of these two shrinking triangles, consecutive rows can be compared *without any wrap in the low address* and without truncating any of the relevant residue counts:
- In an early row, the terminal length is n+1 with n mod P=K−e−1 exactly; the compulsory low addresses therefore all have the same number of copies, and the child at u compares the two parents u,u+1 at the same high address.
- In a late row, n mod P≥P−e, so all the clipped addresses compared are again present at each of the same high addresses in both rows.

Let a(u),a(u+1) be the two counts of odd points above adjacent compulsory residues; let b(u) be the count in the corresponding child residue. All are at least one. The exact XOR relation implies b(u)≡a(u)+a(u+1) mod 2. In particular if both parents have their minimum count 1, the child needs at least 2. Subtract one from every compulsory count, and write E_j for the excess in a row of width w_j of either triangle. Summing the local inequality (a(u)−1)+(a(u+1)−1)+(b(u)−1)≥1 gives
```
2 E_j + E_(j+1) ≥ w_j−1.
```
Hence a triangle of initial width W owes at least ceil(W(W−1)/6) excess odd cells. These excesses are in the compulsory residues; they **do not** offset the separate distinct-high-residue count of the Pascal rank test, because several bits of one compulsory residue still supply just its same two column directions.

Add the two triangle excesses to the exact baseline:
```
Σ_(t=1)^K max(t,C) + C(C+1)/2 − εK
  + ceil(K(K−1)/6) + ceil(C(C−1)/6).
```
The last-bit correction can cost at most ε in each of the first K rows and never appears in the compulsory clipped residues of the later triangle. Minimizing the leading term over K+C=P gives (14/33)P²+O(P): for K≥C the quadratic is (2/3)K²+(7/6)C², minimized at C=4P/11; for K≤C the leading value is no smaller than 11P²/24.

At P=4096, using the [actual anchored prime certificate](https://github.com/eliottcassidy2000/math/blob/f88fb18faac5f9f026892129ed70f0a6b542eacd/research/gilbreath-collar-4096-newest-pivot-sliding-alignment.md), the exact discrete minimum is **7,118,228** for even final height, **7,115,621** for odd. Both minima occur at C=1489. This is a genuine cross-row restriction beyond the per-row counting and excludes no tape merely for unequal multiplicities. It still does not force the integer wall without an upper bound on actual collar mass.

```js
for (const eps of [0,1]) {
 const P=4096; let out=[Infinity,0];
 for(let C=0;C<P;C++){
  const K=P-C;
  const base=K>=C ? C*C+K*(K+1-2*eps)/2 : K*C+C*(C+1)/2-eps*K;
  const y=base+Math.ceil(K*(K-1)/6)+Math.ceil(C*(C-1)/6);
  if(y<out[0])out=[y,C];
 }
 console.log(eps,out);
}
```
