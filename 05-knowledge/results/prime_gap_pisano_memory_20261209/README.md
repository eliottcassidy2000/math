# When the longer gaps supply the arrow

Builds on [the three-current wheel result](../prime_ending_collatz_wheel_currents_20261209/README.md). Keep the named decimal labels even when tournament isomorphism forgets them.

## A short-gap sign law in the iid wheel, versus actual gaps

Take a W-periodic wheel and independently retain each candidate with probability t. Set u=1−t. A candidate pair with k−1 other candidates in between contributes t²u^(k−1). Let x be signed 3→7 minus 7→3. For a physical-gap cutoff g≤8 the only possible contributions to x are + at gap 4 and − at gap 6. Per wheel period, dividing out the common factor t², the contributions are:

| wheel | gap 4 | gap 6 | short-gap total | threshold for positivity |
|---|---:|---:|---:|---:|
| 10 | 1 | −u² | 1−u² | t>0 |
| 30 | 1 | −2u | 2t−1 | t>1/2 |
| 210 | 5 | −2−8u | 8t−5 | t>5/8 |
| 2310 | 45 | −26−64u | 64t−45 | t>45/64 |

These counts are obtained by walking to the target 4 or 6 integer steps ahead and counting allowed slots strictly between. Thus adding the mod-3 sieve makes the *short* and *full* models diverge: the full mod-30 current is t⁴/(1+u⁴)>0, while the short current is negative at low retention. In contrast the bare wheel has positive short current and zero full current. The long-tail cancellation on the mod-30 wheel is exact: as t→0 the short part is −t²+O(t³) and the tail adds t²+O(t³), leaving a term of order t⁴. This is not a uniform assertion about prime gaps.

On the actual prime word through 2,000,000, gap 4 contributes +4,874 and gap 6 contributes −7,372. The cumulative x is −2,498 through 8, +756 through 14, back to −712 through 16, and +1,397 through 24. It stays positive at the remaining observed cutoffs and ends at +747; the >8 tail adds +3,245. So the powers-of-two gap lens {2,4,8} alone would include the forward 4 and miss the reverse 6. Even taking all gaps ≤8 gives the opposite sign from the full word. The twin-prime center rule governs gap 2, not this current.

## Thinning the actual word is a separate operation

Use the finite cyclic word of all 148,931 reduced prime endings through two million (exclude exceptional 2 and 5), then periodically repeat it and independently retain **each visit** with probability t. This is not the model obtained by thinning viable wheel sites. For a periodically repeated word let C_ab(k) count starts of type a whose k-th next label is b, before any thinning. Its expected weighted transitions per period are exactly
\[
 N_{ab}(t)=\frac{t^2}{1-u^n}\sum_{k=1}^n C_{ab}(k)u^{k-1}.
\]
The ending current is still conserved. In the (x,y,z) frame from the prior work, certified evaluations give

| retention | x | y | z |
|---:|---:|---:|---:|
| 1 | 747 | 2659 | 30 |
| 1/100 | 0.00522344 | 0.23921307 | −0.01310732 |
| 1/200 | −0.00529691 | 0.06018885 | −0.00158203 |

First other edges remain strict, because at the last row y>|x|+|z|. At least one reversal of the named 3↔7 arrow lies between 1/200 and 1/100. Both strict boards are strong and hence isomorphic as unmarked tournaments, retaining H=5. This is a concrete failure of using H or the unmarked metagraph node to detect a phase change. No assertion about thinning the infinite sequence of primes follows.

For a certificate without numerical subtraction error, traverse backwards with four future-tail weights R_b; on prepending a label a update R_b to uR_b+1_(a=b). Each summand in the per-period expectation reads the weights before prepending its start. Initialize with one complete backwards lap from zero and use another as the measured lap. At t=1/d keep weights in integer fixed point of scale S=10^12 and floor multiplications by (d−1)/d. Error in an individual weight is at most d/S+d·exp(−n/d), by geometric contraction. Thus individual skew and the two half-sum readings have error at most 2n t² times that bound, below 10^−8 in both rows. Replay uses BigInt.
