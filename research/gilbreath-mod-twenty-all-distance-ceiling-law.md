# Modulus 20: exact optimal fixed cost at every distance

For the prepared four-bit model at common modulus 20, the optimal number of fixed reads to reach pairwise report distance D is
```
f(D)=ceil(59D/42)     for every nonnegative integer D.
```
In particular f(D+42)=f(D)+59 starts at D=0; there is no transient in the **cost**. Distance 42 remains the least positive exact additive period in the cost: if f(D+s)−f(D) were constant for all sufficiently large D, its constant would have to equal 59s/42 by iteration, forcing 42|s. This does **not** claim that every optimum admits subtraction of one distance-42 bank. The [eventual decomposition theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/e40144601e55e2257076cff211e46ed2f67d0876/abstract-concepts/gilbreath-mod-twenty-eventual-optimal-block-decomposition.md) separates this question, and distance-84 banks really can be indecomposable at exact slope.

The [published dual](https://github.com/eliottcassidy2000/math/blob/f906a8cdbb22ddf47d9b06e7f09a7bc3a340efad/research/gilbreath-mod-twenty-primitive-slope-and-optimal-bank-polytope.md) gives the lower bound: witness-pair weights sum to 118 and each prepared row separates total weight at most 84. It suffices to find optimal banks only at
```
1, 2, 7, 12, 17, 22, 27, 32, 37, 42.
```
The [standalone integer replay](checks/gilbreath-mod-twenty-all-distance-ceiling-law.js) contains ten explicit banks on these distances and checks the dual on every address/guard row and the claimed distance on every one of the 120 mask pairs. A numerical optimizer was used only as a witness finder and is not part of the certificate. For example at D=2, the three queries (11,7), (14,11), (14,14) suffice.

## Why these are precisely the primitive cost distances

Write C(d)=ceil(59d/42) and r_d=42C(d)−59d in {0,…,41}. For 0<i<d<42, the equality C(i)+C(d−i)=C(d) is equivalent to r_i≤r_d: the two residues add to r_d or r_d+42, and r_(d−i) is exactly the least nonnegative residue of r_d−r_i. Thus a distance through 42 has no cost-preserving split iff its residue sets a new descending record in the cycle. The residues are (−17d mod 42). The first is 25, the second is 8, and the later records occur at 2+5j, j=1,…,8, since 17·5=2·42+1. The replay certifies that no intervening index beats the record. Induction on d now gives every distance through 42 by concatenation, and larger distances follow by appending a distance-42 bank.

This record-minimum rule holds for any reduced rational ceiling law, regardless of the query geometry. It classifies which **cost distances** require an independent bank, not which optimal multiplicity vectors cannot split. In particular f(2t+e+1)=ceil(59(2t+e+1)/42) is the exact fixed cost for t wrong reports and e flagged erasures in this readout model. No assertion about actual prime masks or the Gilbreath wall follows.
