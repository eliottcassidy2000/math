# The saturated wheel for a signed difference chamber

[The phase automaton](https://github.com/eliottcassidy2000/math/blob/70a603b1a96c3430e8f50e679c3c124e20a08586/research/gilbreath-periodic-phase-parallel-starts.md) supplies exact residue ceilings, not prime sightings. [The full first-fold cube lift](https://github.com/eliottcassidy2000/math/blob/294f43b566cbf3c93c3ac83966e65af0636c5d0f/research/gilbreath-dickson-lift-of-full-sign-cubes.md) shows how a raw residue word and strict signs can be lifted under Dickson. At greater depth, exact ties add a different obstruction: **saturate the integer equality lattice before reducing it modulo the wheel**. Reducing the displayed equality matrix directly can accept a residue word that has no integer lift at all.

## Exact test

Fix the signs −,0,+ of any finite list of comparisons in an absolute-difference triangle of positive half-gaps h∈R^m. If necessary complete the sign list for ancestral comparisons, and examine that completed chamber. On it each compared difference is a specified integer linear form of h: the absolute-value output is the form times its sign, or zero in a tie. Collect the zero comparisons into a matrix A; collect the other signs and gap positivity into strict homogeneous inequalities. Assume this real chamber is nonempty. Let u give the half-gap residues mod M and let b give the first prime's residue mod 2M.

There exists an integer half-gap vector in the chamber and equal to u mod M iff
```
z·u = 0 mod M   for all z in (rowspace_Q A) ∩ Z^m.
```
Indeed take a Smith form UAV=diag(s_1,…,s_r,0,…). The integer kernel in the coordinates y=V^(−1)h has its first r coordinates exactly zero, with no divisibility condition on the remaining coordinates. The saturated row lattice tests precisely those first r coordinates mod M. Once one integer kernel lift exists, take a positive integer point h* in the sign chamber (rational points are dense in its rational equality subspace, then clear denominators). Adding large multiples of Mh* makes all strict inequalities hold without changing the residues or the ties. This establishes the exact lifting condition, with no number-theoretic conjecture.

Under Dickson's prime-tuple conjecture, the same criterion plus
```
gcd(b + 2 Σ_(i<j) u_i, 2M) = 1    for j=0,…,m
```
is necessary and sufficient for infinitely many such consecutive-prime packets. Here necessity refers to arbitrarily late packets; primes equal to wheel divisors are separate finite exceptions.

For sufficiency start with the integer gap lift. Dilate every half-gap by a positive integer equal to 1 mod M and divisible by every prime ≤m+1 not dividing 2M. This preserves signs, exact ties and marked half-gap residues. For all those additional primes, the packet offsets coincide mod the prime and the translation can be fixed to 1. At primes dividing 2M the marked prime residues already avoid zero. Larger primes cannot be covered by the m+1 selected offsets. To make the resulting prime tuple *consecutive*, use a separate fresh modulus for every interior offset not selected: a distinct prime larger than the full offset span. Prescribe that the missing position is zero mod this prime; no target offset is then zero there. All congruences on the translation combine by CRT. The target affine forms have no fixed prime divisor and positive common slope, so Dickson makes them all prime infinitely often while every skipped offset remains composite. This is the [admissible affine tuple hypothesis in Banks–Freiberg–Turnage-Butterbaugh's formulation](https://arxiv.org/abs/1311.7003), not their unconditional theorem that selects only a subset of the desired forms. The dilation does not preserve a prescribed physical span.

## A six-gap false positive for the unsaturated wheel

Use zero-based h coordinates. The chamber realized by h=(6,6,5,7,11,11) has sign rows
```
0-++0 / +++- / 0++ / ++ / 0.
```
After the two outer ties h_0=h_1 and h_4=h_5, the nontrivial remaining equations are
```
h_2+h_3−2h_1 = 0,
−2h_1−3h_2+7h_3−2h_4 = 0.
```
Substituting the first shows the second equals 2(6h_1−5h_2−h_4). Consequently the saturated wheel at M=2 also requires h_2=h_4 mod 2. The half-gap residue word (0,0,0,0,1,1) passes all the displayed unsaturated equations mod 2 but fails this extra test. With b=1 mod 4, all corresponding prime labels are units mod 4. Thus there is no local prime-label wheel obstruction; the failure is an exact equality obstruction. This example is a feasible integer chamber, not a claimed actual-prime chart.

## What this gives the periodic residue ceilings

For a ceiling witness of length L with all prime residues nonzero mod q and a flat **nonzero** first-fold residue, choose the half-gap residues as half the adjacent residue differences. The required strict first-fold comparisons form an oriented path on the half-gaps, so its inequalities always have a positive integer point (use increasing ranks on the directed path and a common positive shift). There are no ties at that fold and the saturation test is empty. The CRT construction therefore attains every such ceiling on actual consecutive primes **conditional on Dickson**, including the 2003-sign residue witness at q=61. Conversely the residue automaton's upper bound is already unconditional. This separates three questions: exact residue maximum, integer signs and ties, and actual prime realization.

## The torsion already occurs in chambers of actual consecutive primes

The synthetic example is not needed to demonstrate the mechanism. The consecutive prime packet
```
4304347, 4304353, 4304359, 4304369, 4304371, 4304389, 4304407
```
has half-gaps (3,3,5,1,9,9) and signs `0+-+0 / +++- / 0++ / ++ / 0`. In addition to h_0=h_1 and h_4=h_5, its ties give
```
2h_1−h_2−h_3 = 0,
2h_1+3h_2−3h_3−2h_4 = 0.
```
Their sum is 2(2h_1+h_2−2h_3−h_4). The candidate (0,0,1,1,0,0) passes every displayed tie mod 2 but not the divided equation. An odd first prime gives unit labels mod 4 across this candidate.

The effect is not just parity. The consecutive prime packet
```
2001697, 2001709, 2001721, 2001731, 2001751, 2001787, 2001793, 2001799
```
has half-gaps (6,6,5,10,18,3,3) and signs `0-++-0 / ++++- / +-++ / -++ / ++ / 0`. Its ties are h_0=h_1, h_5=h_6, and a terminal tie given in that chamber by
```
3(−h_1+h_2−2h_3+h_4+h_5) = 0.
```
The half-gap residues (0,0,1,0,0,0,0) make the terminal row vanish mod 3 identically, but fail its primitive equation. Starting at b=5 mod 6 produces only unit residues mod 6. Among the 2^8 prime-residue words with letters 1 or 2 mod 3, 16 pass the displayed ties and exactly eight of these pass the saturated ties. The latter count is a residue count, not a prime-pattern census. Trial division of each odd integer between the displayed endpoints verifies the two genuine consecutive packets. The false positives are alternate residues tested in those *actual chambers*, not false claims of prime realizations.
