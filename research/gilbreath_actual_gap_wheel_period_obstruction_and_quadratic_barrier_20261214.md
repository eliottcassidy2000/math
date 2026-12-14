# A prime-wheel mismatch floor for actual gaps, and its second-row barrier

**Unconditional.** Let g_0,…,g_(N−1) be any block of N consecutive odd-prime half-gaps (the first prime can be anywhere), S their sum, and μ=S/N. For an integer period P, the following counts E each satisfy
```
     E+1 ≫ N / [P log(2+Pμ)]:
```
the number of exact gap-shift mismatches, and the edits needed to match any exact P-periodic gap template. The same inequality holds **on the joint residue tape** modulo an odd primorial Q=product_(3≤ℓ≤B) ℓ provided Q≥4Pμ and B is the least, or comparable in size to the least, cutoff that achieves this. More precisely, for *any* such wheel,
```
     N ≤ (2BP+1)(E+1) + 2PS/Q
```
for shift mismatches or template edits counted modulo Q. Constants do not require an upper bound on any individual gap. This differs from fixed mod-4 spectral vetoes: it imposes a growing odd wheel and uses the *integer mean* to pay for all exact-periodic pieces. It does not bound runs for a *single* odd prime, or maxima of the gaps themselves.

## Drift of one periodic piece

On a P-periodic half-gap residue segment of length L≥2BP, let A be the sum of its first P half-gaps. The prime labels at one phase of the cycle follow an arithmetic progression of step 2A modulo each odd prime ℓ≤B. If ℓ does not divide A, over 2ℓ successive phase positions at least two actual labels are multiples of ℓ. At most one of them can itself equal ℓ. That is impossible, so every odd ℓ≤B divides A. This argument also works for any positive increasing input labels allowed at most one multiple of each wheel prime.

Every full P-block of the same segment has a positive sum divisible by Q, so the segment's total half-span is at least Q floor(L/P)≥QL/(2P). In fact the observation of all residues away from the wheel primes can buy an endpoint refinement: if every label in the segment exceeds B, the same argument needs only ℓ phase positions, rather than 2ℓ. We use the conservative bound so that it also applies from the anchor.

## Spend total span to rule out too few faults

For shift comparisons cut immediately before the right-hand gap index of each mismatch. Inside each resulting piece every internal shift comparison agrees. For a template, delete the E erroneous sites and use the remaining consecutive pieces. Thus there are at most E+1 periodic patches and their total half-span is at most S. The short patches have total length at most 2BP(E+1); the long ones have total length at most 2PS/Q by the drift argument. Restoring at most E deleted sites proves the displayed inequality. If Q≥4Pμ, at most N/2 of the length can come from the span contribution, giving E+1≥N/(2(2BP+1)).

The prime number theorem (or two-sided Chebyshev bounds) lets the odd wheel reach Q≥4Pμ at B=O(log(2+Pμ)). Exact equality implies equality modulo the wheel, so the exact-gap claims follow without a separate prime gap assumption. For the first N half-gaps from 3, μ∼(log N)/2. In that anchored case this gives a polynomial mismatch floor for every P≤N^τ, τ<1, *on the full integer gaps or a suitable growing joint wheel*, not on the parity tape. At P=1 the same count is the number of first-row differences that are not divisible by the entire wheel. It is not a count for any specified single factor of that wheel.

The argument provides a precise obstruction to long constant-tail or repeated-step toy constructions, such as the optimal bounded-height delayed-carry tail in [Lagrange's note](https://github.com/eliottcassidy2000/math/blob/b059958cad78a0e0d6171f4fb796c116e49f332a/research/gilbreath_sharp_bounded_right_tape_delayed_odd_place_split_20261214.md). A fixed repeated P-block of total A can remain locally compatible with primes for only O(log(2A)) turns. To run T turns in a long consecutive-prime pattern, its step pays an exponential prime-wheel cost in T (up to an absolute change of exponent if the pattern includes small primes).

## Why this does not push through another fold

The half-gap arithmetic progression 1,2,…,r has position offsets j(j+1), j=0,…,r; its first difference row is all 1 and its second row is all zero. This packet is admissible for every r, with **no** growing wheel factor on its gaps: at odd ℓ the image j(j+1)=((2j+1)^2−1)/4 covers at most (ℓ+1)/2 residue classes, and all offsets are even at 2. In contrast, linear offsets with nonzero wheel step cover all ℓ classes once sufficiently many terms are present. The obstruction is geometric degree, not lack of a bigger sieve wheel.

These admissible patterns could be realized by consecutive primes at arbitrary fixed length under Dickson's conjecture: choose a permitted residue for each prime ≤r+1, and assign each skipped offset its own auxiliary prime exceeding the whole diameter. No named offset is hit by such a prime in the CRT progression. Dickson makes the designated forms prime. This is a conditional obstruction to ruling out all arbitrarily long second-row zero runs by local residue admissibility. It is not evidence for a specific upper scale or a counterexample to Gilbreath.

An actual example with seven successive half-gaps 1 through 7 is
```
128981, 128983, 128987, 128993, 129001, 129011, 129023, 129037
```
A sieve through 50,000,000 found it and independently checking the finite span with trial division confirms consecutiveness. The first row has six ones, the second row five zeros. Thus a small tape whose wheel is large enough to distinguish it from *periodicity* need not contain any nonzero color in a particular higher row.

For a fixed finite replay, the first 262,144 actual gaps give the following modulo-wheel shift counts. These primes' gaps are smaller than the listed Q values on the replay, so the observed wheel and exact counts happen to coincide. The theorem itself does not require this.

| P | B | Q | observed E | rigorous minimum E from the inequality |
|--:|--:|--:|--:|--:|
| 1 | 7 | 105 | 253032 | 16220 |
| 2 | 7 | 105 | 241111 | 6858 |
| 10 | 11 | 1155 | 241352 | 1046 |
| 30 | 13 | 15015 | 241259 | 326 |
| 64 | 13 | 15015 | 241336 | 148 |
| 128 | 17 | 255255 | 241070 | 59 |
| 256 | 17 | 255255 | 241059 | 29 |
| 1024 | 19 | 4849845 | 240515 | 6 |

The lower column is a worst-case deterministic price, not a fit to the numerical frequency. Analytic sign tests, joint integer residue tests, and actual mod-3 runs after nonlinear folding remain different obligations.
