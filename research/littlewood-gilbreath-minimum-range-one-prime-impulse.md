# A mod-3 prime wheel forces one impulse at minimum range

This sharpens the [all-depth binary reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/4c854f592ca00d666d8be44e519a86e29da4a6d4/research/euler-gilbreath-minimum-range-power-of-two-rigidity.md), whose prime estimate treated the Mersenne depths. The new step is to apply the mod-3 gate to the two gap levels *before* counting periods. It is analogous to the [Fermat three-form sieve](https://github.com/eliottcassidy2000/math/blob/c43a6e0477d6361babfd9a7067f98d538171582d/research/heraclitus-fermat-quarter-depth-three-form-sieve.md) in that it uses individual marked positions, not just an aggregate residue or rank.

## Exact statement on prime windows

Let N=d+L consecutive half-gaps of primes greater than 3 have range q≥2, with 3 not dividing q. Suppose all L entries at depth d≥2 of absolute differencing are positive multiples of q. Then the initial window consists of a single exceptional half-gap and a repeated half-gap a divisible by 3. In particular
```
L <= 2^v₂(d+1).
```
This is a theorem for actual consecutive primes, but only under the minimum-range hypothesis: the initial range is exactly the modulus q.

**Proof.** Range never exceeds q in any difference row; the last entries are all q. The cited binary reduction follows by reverse propagation: a difference q forces its two parents to be endpoints of their length-at-most-q range, and any neighboring difference in {0,q} forces the next parent to be an endpoint too. Each upstream row must contain a q (or both initial endpoints), otherwise no downstream q is possible. The two initial levels thus differ by q.

Since every recorded prime avoids zero mod 3, there are only two permitted residue states. If neither gap level is zero mod 3, the gap residues must alternate and so the levels alternate, since they differ mod 3. This gives an all-zero second difference row, impossible. Thus one level is zero mod 3. The other level, having a fixed nonzero step, can occur at most once: the first such step goes from one allowed state to the other, and a second would hit zero. The last row excludes zero occurrences, proving the one-impulse statement.

At depth d a binary impulse is the reversed Pascal row mod 2, extended by zeros. Write r=v₂(d+1), so the trailing r bits of d are ones. An index survives precisely when it is a submask of d, from (1+X)^d=∏_{i: d_i=1}(1+X^(2^i)) over F₂. The surviving indices consist of blocks of exactly 2^r consecutive indices, separated by zeros at the next bit. Hence L≤2^r. With only the mod-3 gate imposed, every block can be attained: put one exceptional residue transition at the chosen impulse and start on the appropriate one of the two nonzero residues. This last construction is not a claim of prime realization.

## The ordinary primes give a second fence

Let ℓ(a) be the smallest prime not dividing the repeated ordinary gap 2a. Provided the primes in the window all exceed ℓ(a), each of the two constant-gap stretches has at most ℓ(a)−2 gaps; with ℓ(a) points its progression would contain a multiple of ℓ(a). Therefore
```
d+L <= 2ℓ(a)−3.
```
In particular with half-gap cap H this forces d+L=O(log(2H)) for windows above the relevant small wheel: the primorial below ℓ(a) divides 2a. A hypothetical Cramér-scale gap cap would make this a log-log-depth cutoff in this chamber, not on the general Gilbreath wall.

At a Mersenne depth d=2^r−1, equality in L≤2^r requires a centered impulse with d common gaps on both sides. For primes exceeding d+1, the repeated ordinary gap must be divisible by the primorial through d+1. Thus at d=7 a full eight-cell run requires a repeated ordinary gap divisible by 210. For d even the mod-3 ceiling is already one cell.

## Replay

Enumerate all consecutive prime windows starting at p≥5 and ending at or below 5,000,000; for each d=2,…,8 use windows of d+2^v₂(d+1) half-gaps. Require two values at distance q≥2, 3∤q, and last row constantly q. The exact equality counts by depth are 10837, 2, 0, 0, 0, 0, 0. First depth-two witness: start 47, half-gaps (3,3,1). First depth-three witness: start 344231, half-gaps (3,3,3,1,3,3,3), depth-three output (2,2,2,2). Zeros at the deeper finite cutoffs are not global nonexistence statements. When 3 divides q, the two levels can be indistinguishable on the mod-3 wheel and the impulse proof does not apply. Nor does it treat range larger than q.
