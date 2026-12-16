# Collatz marked returns are sparse; first-crossing fibers need not be

Write the signed shortcut map as (T_s(x)=x/2) on even inputs and ((3x+s)/2) on odd inputs, (s=±1). This note answers two questions raised by the concurrent [translated interval occupancy bound](https://github.com/eliottcassidy2000/math/blob/f424d5cdf976e4ae06a9d949f4a7812c0aaeab7d/research/collatz-recursive-occupancy-entropy-threshold.md) and the [first-crossing logarithmic saving](https://github.com/eliottcassidy2000/math/blob/0872c84b679ab2d631a4c0ca3d7961eb99b130d0/research/collatz-individual-orbit-power-sparsity-from-parity-survival.md). It separates actual repeated return blocks from many distinct return words sharing a first-crossing endpoint.

## A repeated parity block gives at most logarithmically many hits

Fix an exact period word (W) with (k≥1) shortcut letters, (o) odd. Its map is (F(x)=(Ax+C)/B) with (A=3^o), (B=2^k). In (r) consecutive copies, let (x_0,ldots,x_r) be the marked boundary heights. If they are nonconstant, their successive differences are nonzero and have the same sign. Since (Delta_i=(A/B)^iDelta_0), coprimality and integrality of (Delta_{r-1}) give
```
Δ_i = u A^i B^(r−1−i),  u a nonzero integer.
|x_r−x_0| = |u| (A^r−B^r)/(A−B) ≥ B^(r−1).
```
Thus any translated height interval of length (L≥1) contains at most (2+lfloorlog_B Lfloor) such marked visits: an interval cuts a monotone boundary subsequence in consecutive order. Apply the same argument to each of the (k) phases using a cyclic rotation of (W). An entire periodic stretch with period (k) contributes at most (k(2+lfloorlog_B Lfloor)) visits from a nonrepeating orbit. For fixed (k) this is far below the power bound. Exact finite spacing here comes from the base-(B) carry, not from assuming the repeated word contracts. A modular return alone does not identify (W).

## The variable-time first crossing can have logarithmic multiplicity

On either rail there are arbitrarily large (X), a genuine finite positive trajectory with distinct heights, and (Omega(log X)) marked sources in ([X,2X]) whose **first prefix with bare multiplier below (1/2)** ends at exactly the same height, below (3X/4). The maximum crossing length used is (O(log X)); this therefore saturates the order of the trivial time-offset multiplicity bound. This concerns actual finite trajectories, not necessarily nonrepeating infinite trajectories.

For the construction, set (a_0=1), and maintain the bare multiplier (a_jin[1,3)): multiply by (3/2) if (a_j<2), and divide by 2 otherwise. This makes (log_3 a_j) the irrational rotation by (log_3(3/2)); in the log coordinate both moves are the same modulo 1. Choose infinitely many lengths (k) with (1<a_k<17/16). Equidistribution gives a positive proportion of indices (j<k) with (9/8≤a_j≤7/4). Append one additional even step after time (k), making the final coefficient (a_k/2<17/32).

For each selected (j), all intermediate relative coefficients are (a_i/a_j≥4/7>1/2) for (j<i≤k), but the final relative coefficient (a_k/(2a_j)<1/2). Each selected suffix therefore hits the same endpoint on its own first crossing. Distinct suffix lengths are essential.

Every specified finite shortcut word is realized on a unique residue class mod (B'=2^{k+1}) on each rail. Inductively, changing a seed by (2^i) leaves the first (i) parities fixed and flips the next, because the affine slope at time (i) has odd numerator and denominator (2^i). Use the least representative plus one of the positive multiples (B',2B',ldots,(1+{k+2choose2})B'). Each equality of two heights excludes at most one seed: all the slopes (a_i), including the final one, are distinct by unique factorization. Hence some such seed (X) gives a trajectory with no repeated height, and (log X=Theta(k)).

For all these prefix maps the affine intercepts have absolute value (O(k)): each odd addition is ±1/2, and every later slope from one prefix to another is the ratio of their bare slopes, bounded by 3, including at the final step. Consequently selected heights are actually in ([X,2X]) and the endpoint is actually below (3X/4), for sufficiently large (k). Both signs satisfy the same bound. No extension to an escaping orbit is assumed.

## What this rules out

An unweighted map from each good source to the endpoint of its variable-time first coefficient crossing can lose a full logarithmic factor, even on one genuine finite trajectory. The existing fixed-time map avoids those collisions. This does not rule out a sharper range bound from a different injection, or using additional restrictions on a hypothetical infinite escaping trajectory. A separate integer check on both rails through 512 candidate prefix lengths represented the selected branches and their first crossings, including a 504-letter prefix with 238 selected sources (the replay used a slightly different interior selection band). The two mechanisms here are different: repeating one exact block forces geometric spacing, while distinct nested suffixes can all terminate at the same crossing.
