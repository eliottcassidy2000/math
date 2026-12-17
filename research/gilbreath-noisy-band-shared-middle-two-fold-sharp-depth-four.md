# Shared middle parent: a second improvement to noisy-band decoding

The [one-fold Fibonacci band enclosure](https://github.com/eliottcassidy2000/math/blob/cf86cdc4ff7a407b3ea16c693ff8e569d0901703/research/gilbreath-noisy-dyadic-period-fibonacci-threshold-and-prime-rails.md) gives the first improvement over doubling. Keeping a *common* middle vertex for two folds improves the growth constant again, and gives the **sharp universal band-separation threshold at depth four**.

Normalize the width to U=1 by scaling. Subtract a common background at depth zero. At row r let the cold bound be C_r and the hot interval be [H−L_r,H+1]. Start with L_0=0,C_0=1 and L_1=C_1=1. For r≥2 use
```
L_r = L_(r−1) + C_(r−1)
C_r = max(C_(r−2), L_(r−2)+1).
```
If H>L_d+C_d, the entire depth-d output separates exactly by the r-fold binary Pascal mask. The proof is by induction, since the displayed bounds are nondecreasing. The hot estimate is the one-fold comparison of one hot with one cold. For cold we can look back two rows: the input is a triple (x,y,z), and the two-fold output is ||x−y|−|y−z||. Its bit is the XOR of the *endpoints*. Therefore whenever the result is cold, the endpoints are in the same band. The common y cancels in the reverse-triangle inequality
```
||x−y|−|y−z|| ≤ |x−z|.
```
The last difference is at most that band's width, either C_(r−2) or L_(r−2)+1. No independent copies of y or independent transport errors may be introduced here.

Since C_r=L_(r−2)+1 for r≥2, M_r=L_r+1 starts (1,2,3) and obeys M_r=M_(r−1)+M_(r−3). The asymptotic growth base is the positive root of x³−x²−1, about 1.46557, instead of the golden ratio or 2. At depth 20 the sufficient multiplier is 4,022 instead of 28,656. Restore arbitrary U by multiplying the bounds by U.

## Depth four is sharp, and the improvement occurs on actual primes

Here (L_4,C_4)=(5,3), so H>8U is sufficient. At H=8,U=1, the input tapes (1,8,9,9,0) and (9,0,1,8,0) both output 3 at depth four, but their endpoint bits give respectively 0 and 1. Thus no deterministic read of the output value alone can always identify the label at the excluded equality, even allowing a nonlinear decoder. This proves sharpness of the uniform threshold at depth four, not at all depths.

Actual consecutive primes (96797,96799,96821,96823,96827,96847,96851) give half-gaps (1,11,1,2,10,2), two overlapping hot positions, and fourth differences (7,5). Bands [1,2] and [10,11] have H=9 and U=1, passing the new threshold but not the Fibonacci threshold H>12U. The prime interval was replayed by sieve; the two abstract threshold tapes were replayed by integer absolute differences.

## Structural transfer

The earlier [bundled frieze closure](https://github.com/eliottcassidy2000/math/blob/abf284404e726725fddfec0f9675a2e67a1de8f2/research/frieze-bundled-cross-brackets-odd-cycle-determinant-gauge.md) keeps a common anchor rather than comparing free gauges. The analogous move in this proof is keeping the shared y, not just the two child ranges. The [integer Rule 90 carry](https://github.com/eliottcassidy2000/math/blob/f3f57d660ecf65bb215971f185a3405a19107791/research/rule90_dyadic_frobenius_defect_odd_cycles_chanpak_mark_20261214.md) says why the dyadic endpoint stencil does not determine the integer value; here the carry is bounded by the actual endpoint distance. The [analytic-fold extreme ledger](https://github.com/eliottcassidy2000/math/blob/0baba769757cec940c861d932f0c8b1ac1954012/research/gilbreath-exact-extreme-folds-linear-residue-piece-budget.md) motivates carrying only an extremum once a common map is certified. The step does not constrain the arithmetic cumulative drift of unrestricted prime gaps, and does not resolve the prime-2 wall.
