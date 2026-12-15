# Mixed two-halving table rails are affine CRT cylinders

Use the [fixed-sign rail](https://github.com/eliottcassidy2000/math/blob/4eddda5375d4a48eedb312faa3fa6fa26fc236c4/research/heraclitus_fermat_offset_bott_wedge_two_sided_collatz_rail_20261215.md). A physical modulus is m_i=8h_i+ε_i; its two-halving entry is (3m_i+ε_i)/4=6h_i+ε_i. If this entry is the next modulus 8h_(i+1)+ε_(i+1), keep the new sign as a second mark. The exact transport becomes
```
4h_(i+1)=3h_i+c_i,   c_i=(ε_i−ε_(i+1))/2 .
```
It is an integer affine path; restricting h to a sufficiently large positive interval retains positivity when it is needed.

## Arbitrary prescribed signs, backward and forward

Fix the central sign ε_0. Given a forward sign word of length j, define C_F=Σ_(i=0)^(j−1)3^(j−1−i)4^i c_i. Given a backward sign word of length k, define C_B by the same formula on its transfers from −k to 0. A supplied h_0 follows both words exactly when
```
3^j h_0+C_F ≡0 mod 4^j,     4^k h_0−C_B ≡0 mod 3^k.
```
Indeed the path endpoint yields the corresponding relation. Conversely the forward relation reduces to every earlier prefix since all later terms have the appropriate factor of 4 and powers of 3 are invertible there. The backward relation similarly reduces to each earlier backward prefix modulo powers of 3. Every pair of words therefore specifies exactly one residue class modulo 4^j3^k. Distinct words cannot use the same class: from a forward step the two sign choices require distinct residues mod4; in reverse they require distinct residues mod3. Thus all mixed signed rails together occupy exactly 2^(j+k) distinct classes, density 2^(−j)(2/3)^k. The constant-sign rail is precisely the zero class (when both words keep ε_0).

Using the [whole square sieve](https://github.com/eliottcassidy2000/math/blob/39a7c750296f4a9d90939ec322e7b05169c389f9/research/fermat-offset-whole-square-larger-sieve-and-dyadic-phases.md) on any one of these classes gives O(1+sqrt(H/(4^j3^k))), since the affine reparameterization permutes the local residues at odd primes other than three. For a bank of B words take B times that bound, or the original O(sqrt H), whichever is smaller. For example a budget of d sign switches admits at most Σ_(i≤d) binom(j+k,i) words. The exponentially many forward sign words would cancel the square-root gain if used without such a restriction; the sign word itself is part of the price. These are locally surviving offsets following a table rail by prescription, not a claim that actual competing orientations move along that rail.

## The first mixed product and the old sandwich

In homogeneous coordinates a step is [3,c;0,4] up to projective scale. Starting positive, ++− and +−− are the two one-switch words of length two. They have the same linear part 9/16 and final sign, but different affine corrections 4/16 and 3/16. They require h≡12 and h≡5 mod16, respectively. This realizes a small exact noncommuting carry: it is not the [matrix multiplication exponent 9/4](https://github.com/eliottcassidy2000/math/blob/3fe2d99b5eacf64aae9cfa7ba5832e7bdce1a3a6/01-canon/theorems/THM-4568-the-nine-fourths-growth-lemma-is-exactly-sharp.md), whose growth lemma uses the shared shifted tripling with a fixed repelling point. Here the two orders of a switch have different constants after projective normalization.

If a fixed odd prime-power wheel is additionally required to support the square root of 2ε at every sign seen on the rail, all sign changes are possible on that wheel precisely when every prime of it is 1 mod8. A wheel with only one global feasible sign forces the constant word; a wheel with no global feasible sign supports no word. The three [dyadic sandwich seeds](https://github.com/eliottcassidy2000/math/blob/3fe2d99b5eacf64aae9cfa7ba5832e7bdce1a3a6/05-knowledge/results/simplex_tournament_mod18_20261205/TWIN-WHEEL-CONDUCTOR-TILING-PRODUCT.md) illustrate all distinctions when the wheel is the product of the two flanks: at 2, (1,3) supplies just the minus sign; at 4, (3,5) already fails locally at 5; at 8, (7,9) passes on both flanks separately but they prescribe opposite signs, so no global square root in the signed wall exists modulo 63. This obstruction differs from twin primality, and the separate norm or regulator should not be substituted for the common sign. It also matters that the table modulus 8h−1 itself cannot support the −2 wall (its Jacobi symbol is −1); the test here is on a separately named odd wheel.
