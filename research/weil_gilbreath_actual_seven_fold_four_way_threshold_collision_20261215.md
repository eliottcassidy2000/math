# Four threshold channels are already necessary on actual consecutive primes

This transfers the [depth-seven chamber obstruction](https://github.com/eliottcassidy2000/math/blob/d79cfc0fb2cdc3588313f38b9a72ea4a11ee29b6/research/heraclitus_gilbreath_threshold_collision_dyadic_color_sweeps_20261215.md) from arbitrary tapes to one actual prime window. It is a threshold-read obstruction, not a gap distribution or prime-2 wall result.

Start at this consecutive list of ten primes:
```
473009 473021 473027 473089 473101
473117 473141 473147 473159 473167
```
The nine half-gaps are (6,3,31,6,8,12,3,6,4). All adjacent differences used in seven folds are nonzero. Let a_i denote the original nine formal half-gap variables in the open sign chamber of this tape. At the indicated rows, compute rightmost minus leftmost:
```
depth   index gap   folded row             signed outer form
    0           8   6 3 31 6 8 12 3 6 4   a_8 − a_0
    4           4   2 1 18 2 4            a_0 − a_8
    6           2   16 1 14               a_8 − a_0
    7           1   15 13                 a_8 − a_0
```
The common magnitude is 2. In a bank that partitions named edges into channels and sweeps all thresholds independently in each channel, any shared channel for two of these edges gives two identical columns, regardless of mesh resolution. Therefore at least four channels are necessary on this actual window to read those four marked edge directions. The identity of linear forms, up to sign, also certifies that it is not an accidental equality at the one integer tape. This is a lower bound for this read model, not a claim that four channels recover every edge on every particular tape with accidental coincidences.

## Finite replay

Sieve the odd primes through 12,000,000. For k below, start at the initial half-gap row of each complete window of 2^k+1 gaps, and test its outer edge at depths 2^k−2^j (j=k,…,0). Require strict folds and equality of the signed coefficient vectors up to sign.
```
 k   windows tested    full chains     with all primes congruent mod 4
 1         788056       448195                            27801
 2         788054        74015                              385
 3         788050          103                                0
 4         788042            0                                0
 5         788026            0                                0
```
The displayed witness is the first full chain for k=3. A separate sieve to 100,000,000 gives 1,779 complete windows of ten consecutive primes all equal mod 4; none pass even the numerical four-way strict test at these initial-row locations. These are finite assertions about **initial half-gap rows**, not an exclusion for arbitrary folded starts or higher ranges. To reproduce the table:

```text
Sieve integer primality; keep p[0],p[1],... all odd primes in order.
For each k, set m=2^k, and scan every i with i+m+1 < number of primes.
  Start a[j]=(p[i+j+1]-p[i+j])/2 for 0<=j<=m, and B[j]=unit vector j.
  For t=0,...,m-1:
    If m-t is a power of two, record B[last]-B[0].
    Unless this is the last row:
      For every adjacent pair compute s=sign(a[j+1]-a[j]).
      Reject the window if any s is zero.
      Replace a[j] with s*(a[j+1]-a[j]) and B[j] with s*(B[j+1]-B[j]),
        using the old row to form every new entry.
  Count iff all recorded vectors agree up to sign and the initial distance is nonzero.
  In the mod-4 subcount, also require p[i],...,p[i+m+1] equal mod 4.
```
The implementation screened the numerical outer values first, then propagated coefficient vectors on the survivors. There is no rounding and the sieve tests every integer between witness endpoints.

## Conditional transfer at every depth and with prescribed modulus

Only this paragraph uses the [Hardy–Littlewood prime tuple asymptotic](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/5327-11511_2006_Article_BF02403921.pdf), for fixed admissible offset sets. Any fixed strict real chamber of positive tapes contains a rational tape. Clear denominators, then scale the resulting positive integral half-gaps by a multiple of M and of all primes at most the total tuple length n. The positive consecutive differences of the desired prime offsets are twice these scaled half-gaps. Thus all desired offsets agree mod 2M and modulo every prime at most n. Their offset set A is admissible: small primes miss a residue because all offsets coincide there; a prime larger than n misses one because there are only n offsets. Positive scaling keeps the entire chamber and its formal collision identities.

For the full set A, the tuple asymptotic counts a positive constant times X/log^n X translates with starting point in [X,2X]. Any intervening unwanted offset h contributes only O(X/log^(n+1) X) translates with A∪{h} simultaneously prime if that enlarged set is admissible, and only finitely many translates otherwise (its obstructing prime must equal one of the shifted primes). There are finitely many fixed h in the template. Hence asymptotically almost all of the prescribed prime tuples are already **consecutive**. In particular the worst dyadic chamber for any fixed depth would be seen on actual consecutive primes of equal residue mod 2M, conditionally. Here the local congruence barriers are removed exactly, but the simultaneous-primality input is unproved. This does not give uniform parameters for growing depth, a frequency for a random prime window, a maximum gap estimate, or the leading-one property.

[Local turn atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/ba9afafd4bd0a2d4163d88d8a4c758816b540381/abstract-concepts/gilbreath-local-turn-and-joint-threshold-rank.md) isolates the adjacent collision; [the three-fold classification](https://github.com/eliottcassidy2000/math/blob/390f18fb9e3f53426494afff79332089ef95db03/research/nemenyi_gilbreath_three_fold_threshold_collision_two_chambers_20261215.md) distinguishes factored and unfactored returns; [fixed-prime-power phases](https://github.com/eliottcassidy2000/math/blob/cb446a6c2b0fadf374d33a46dab4c94efd113b01/research/gilbreath_partitioned_sieve_fixed_prime_power_phase_extension_20261215.md) give unconditional congruence-marked prime panels but do not force simultaneous primality of an arbitrary prescribed offset pattern.
