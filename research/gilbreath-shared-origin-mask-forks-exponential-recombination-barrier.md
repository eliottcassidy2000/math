# A late Pascal mask fork cannot quickly recombine at the same limit

The [shared-origin diamonds](https://github.com/eliottcassidy2000/math/blob/7fae4d2c17d452a83af037dd5496ab5e7b52e87a/research/ramanujan-gilbreath-shared-origin-recombining-diamonds.md) vary the marked gaps while keeping the masks fixed. Changing the masks themselves has a different arithmetic cost. Suppose two width-b full/alternating trains have the same origin through block s−1, a common fixed filler C, and marked gaps in the same near-doubling band
```
                     |G_i−λ·2^i| ≤ A i^B,     λ>0, B≥0.
```
If their mask words differ between blocks s and t, and their seams at the end of block t coincide as integer addresses, then
```
                    λ·2^s ≤ (C+4A) Σ_(i=s..t) i^B.
```
In particular such a fork cannot rejoin by any polynomially later block index as s→∞: it needs t=Ω(2^(s/(B+1))). This is an obstruction to a named seam merge, not to having two branches separately pass every wheel or to keeping one bank of omissions.

## Proof

Let w_i=1 for alternating and 2 for full. The total increase across block i equals
```
              (b/2) [w_i G_i + (2−w_i)C].
```
Take the difference of the two trains' cumulative seam positions and divide by b/2. It is
```
          λ Σ_(i=s..t) (w_i−w'_i)2^i
          − C Σ_(i=s..t) (w_i−w'_i) + error,
```
where the error's absolute value is at most 4A Σ i^B. The first sum is nonzero for two distinct binary words: writing w_i=1+a_i, the common sum of the 2^i cancels, and a_i∈{0,1} has unique binary expansion. Moreover the integer difference is divisible by 2^s, so its magnitude is at least 2^s. The claimed inequality follows at equal seam positions.

A consequence is a support lower bound for shared-origin branching: if from a single prefix every mask word through t is represented in such a band, and (C+4A) Σ i^B<λ·2^s, the union contains **at least 2^(t−s+1) distinct end seams**. Thus the trick of counting one seam for an entire dense tree cannot be carried from varying gaps to varying masks in a short window. This complements the [sparse shared-omission tree](https://github.com/eliottcassidy2000/math/blob/0dcbcc7c1bf254395a9c90eb839364b59093dddb/research/heraclitus_gilbreath_fixed_limit_shared_prime_omission_tree.md). The result does not infer that the many distinct seams cover any particular prime wheel.
