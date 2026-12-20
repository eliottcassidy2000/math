# Depth nine, deficit two: exact mod-three law

Let M≥2 be an integer cap, let an integer cone of depth nine have apex M−2, and require that the positive half-gaps x_i+1 obtained from its base have a translate avoiding 3 on all eleven prime positions. The exact maximum of the smaller endpoint distance to {0,M} is
```
M ≥ 14:  6 if M ≡ 2 (mod 3); 3 otherwise.
M=2,…,13:  1,1,2,2,3,3,4,3,3,5,3,3.
```
In particular the wheel bound is 6, versus [8 without the wheel](https://github.com/eliottcassidy2000/math/blob/75cd04b2fae5af88499486ac57f24754e75dcd6c/research/gilbreath-depth-nine-small-deficits-affine-cap-census.md). The deficit-one wheel factor of 2 does not scale linearly to deficit two.

For M≥14 congruent to 2, a uniform attaining row is
```
M−8, M−6, M−3, M−1, M, M, 0, M, 2, M−6.
```
The reverse implication can be checked by forward differences: row five is (0,M−1,M−2,M−3,M−4), then row six is (M−1,1,1,1), and row seven is (M−2,0,0). For M≡2 the half-gap prefix offsets mod 3 omit residue 1. The endpoint costs are 8 or less on the left and 6 on the right, with minimum exactly 6 since M≥14. At M=14 the same word, after adding one to each entry and doubling to get full gaps, misses at least one residue mod each of 3,5,7,11. There are only eleven positions, so all primes ≥13 miss a residue automatically. Thus 6 is attained even for all-prime-admissible templates.

## Finite verification covering all caps

Use [Cauchy's integer inverse replay](https://github.com/eliottcassidy2000/math/blob/cdff463c0251917fc5a90e0948fee3a308fe04f3/research/cauchy-gilbreath-unit-deficit-exact-balanced-endpoints.md), initialize its apex at M−2 and before updating best[9] discard any row whose half-gap prefix offsets hit all three residues. In pseudocode, add this just before the objective at a completed base:
```js
if (k===N) {
  let a=0, mask=1;
  for (const x of v) {
    a=(a+2*(x+1))%3;
    mask|=1<<a;
  }
  if(mask===7) return;
}
```
Run for M=2,…,283. The cap-transfer proof in [the unit-deficit note](https://github.com/eliottcassidy2000/math/blob/5c1bba15d866a23eae493e542efb17f596efbd1a/research/hadamard-gilbreath-unit-deficit-sharp-depth-seventeen.md) applies with every deviation bound multiplied by 2: all nearest-cap bits and signed errors are transferable for M>2(70+2·35)=280. Staying in the same cap class mod 3 retains every offset residue by [wheel transport](https://github.com/eliottcassidy2000/math/blob/9c2b742d942d4b7af05b178559b8d7bb1e6b25aa/research/hadamard-gilbreath-unit-deficit-depth-nineteen-and-wheel-interface.md). The final three replay scores are 6,3,3. These are necessary admissibility tests, not realizations by consecutive primes.