# When a chord staircase certifies signed Collatz descent

This note uses the [ordered snapped Pell chord](https://github.com/eliottcassidy2000/abstract-structures/blob/7e8eafdd4d310fbfdb2a61e7ddb84dec297a65c1/abstract-concepts/pell-snapped-chord-exact-previous-rung-word.md), not just its area. It gives a sharp local test at slope 5/2 and a different sharp threshold for arbitrarily long no-descent prefixes. Neither is a claim that actual Collatz orbits eventually enter the selected code.

## The block compiler

On rail s=+1 or -1, let T_s(n) be n/2 at an even n and (3n+s)/2 at an odd n. At each unit column of a chord of slope 2+f, for rational 0≤f≤1, read the staircase rise 2 as parity block 10 and rise 3 as parity block 110. Use the periodically continued lower staircase: rises are 2+floor(if)-floor((i-1)f). A phase is a named bit position in the circular binary word. A parity prefix of length L specifies exactly one residue modulo 2^L on each rail: inductively changing a seed by 2^L changes T_s^L by the odd factor 3^a, where a counts odd steps along the prefix. Thus choosing the last bit never destroys realizability and arbitrarily large seeds are available.

At f≤1/2 the 3-rises are isolated, including across the seam. Indeed two consecutive 3-rises require a floor increase of two in 2f≤1. Every phase begins with exactly one of 0, 10, 11010. The first descent for any seed n>1 realizing this prefix is exactly at step 1, 2, or 5 respectively. At 10 the endpoint is (3n+s)/4; before this, the first odd step rises. At 11010 the five endpoints are
```
(3n+s)/2, (9n+5s)/4, (9n+5s)/8,
(27n+23s)/16, (27n+23s)/32.
```
On the plus rail the class is 11 mod 32; on the minus rail it is 21 mod 32. Their least positive members establish the necessary inequalities for the whole class, or one can compare each displayed affine expression with n. At f>1/2, the 3-rises are a majority, so some cyclic phase begins 11011; every multiplier through step five exceeds one. For arbitrarily large legal seeds, neither rail descends in those five steps. This proves the sharp 5/2 cutoff for this compiler.

For Pell chord (R,0)→(S,S), reflect the horizontal displacement u=R−S and write (r,s0) for the preceding Pell rung. Then u=r+s0 and S=2r+3s0. It has s0 long blocks, so its S bit phases split as (u,u,s0) among first drops at (1,2,5). These proportions tend to (√2−1,√2−1,3−2√2). At (R,S)=(99,70) the split is (29,29,12); its 12 longest phases are exactly the long rises of the chord. This is the same marked count 12 that appears in the (17,12) width-two linear-extension realization of [Chan–Pak, Theorem 1.6](https://www.math.ucla.edu/~pak/papers/CF8.pdf#page=2), via the ordered chord identity. It is not a bijection of these phases with linear extensions.

Every Pell rung after the first presents all three prefix classes. They cover exactly 25 of the 32 seed residues (apart from 1): even residues, the 10 class, and the 11010 class. This is a certificate for that union, not a classification of all rapid descents. For example, on the plus rail 3 begins 1100 and first drops at step four, outside this chord certificate.

## A second, larger threshold

Put f*=log(4/3)/log(3/2). For real leading multipliers the short block has gain 3/4 and the long block 9/8; a block run of length m with b long blocks has multiplier (3/4)^m(3/2)^b. At a phase on a block boundary, |b−mf|<1 for every run by telescoping the floor increments. Thus for f<f* every boundary phase has a contracting block prefix once m(f*−f)>1. Starting inside a block gives at most two initial shortcut steps before a boundary, with multiplier at most (3/2)^2. Taking m(f*−f)>3 gives a common contracting prefix for all phases. For each fixed chord there are finitely many phases, and a common finite sufficiently-large-seed threshold makes the additive constants harmless on both rails. This argument does not claim the same for every small seed.

For rational f>f*, the sum of log gains over a period is positive. Start just after a global minimum of its log-prefix sums over one period. Every circular block prefix has nonnegative log gain: a wrapped prefix adds the positive period sum. Every nonempty prefix in fact has positive gain because a positive power of 3 cannot equal a positive power of 2. Inside a block, before its last step, the multiplier from its own starting point exceeds one. Therefore this single phase has positive log gain through every finite nonempty prefix. For any prescribed horizon, take a sufficiently large legal seed in its parity residue class, so all of those affine steps stay above the seed on either rail. The phase works at every horizon with possibly different seeds. Equality at f* cannot occur for rational f: clearing a denominator in the zero-log relation would give an equality of positive powers of 2 and 3.

Thus there is a region between the two thresholds where five steps fail for some phase but a longer finite phase-uniform test exists for sufficiently large seeds. At f=1 the all-110 code agrees with the archived rising-block obstruction.

## Exact check and scope

Enumerated every phase of the first six Pell rungs (last R=19601, S=13860). At every phase tested each applicable residue representative from 33 through 64 on both rails. All 338,380 phase/rail/representative checks agree with the first-hit formula. The minimal seeds and hostile phases are covered by the proofs above.

The relevant geometry is the exact chord `An+C=Mn` for a shortcut prefix with output (An+C)/M. The circular arc is not an interchangeable descent cutoff, since being inside a circle only gives a Euclidean-norm bound; the inequality itself follows just by clearing the positive denominator. The outer Gauss discrepancy and Chan–Pak's conjectures remain outside this certificate. The new distinction is between geometric slopes that enforce short local returns in the chosen compiler and those that allow arbitrarily long no-return realizations.
