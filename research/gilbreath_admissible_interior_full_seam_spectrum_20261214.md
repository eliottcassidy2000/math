# Every seam height for arbitrary admissible interiors at odd modulus m>3

Start from the [balanced-phase concept atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/d5e7d85f450be8d6df423c501631cf52a8a1b76d/abstract-concepts/gilbreath-balanced-divisors-periodic-tent.md) and the [exact centered-spike interior test](https://github.com/eliottcassidy2000/math/blob/32d6ff1ba239d8ba44c17b252686ee8c46eca2b6/research/ramanujan_gilbreath_centered_spike_exact_prime_wheel_density.md). Modulus 3 is special: in the [width-seven spectrum](https://github.com/eliottcassidy2000/math/blob/2ffc0dc1ec05a5e7cbf8fe9200602b854e880974/research/weil_gilbreath_width_seven_complete_admissible_seam_spectrum_20261214.md) it forbids two seam classes. At larger odd marking moduli those exclusions do not generalize, even if the interior is held fixed and need not be symmetric.

**Theorem.** Fix odd m>3, a reduced phase a mod 2m, and any finite interior half-gap word G of positive multiples of m whose named prime offsets are admissible. For every desired first-meeting seam S≥0 and lower floor H≥0, one can add two exterior gaps so that:

1. both exterior primes are out of phase a mod 2m;
2. the enlarged tuple of named prime positions is admissible, with its first inside prime fixed in phase a;
3. neither rib reflects before meeting, and both final rib heights exceed H and have difference exactly S.

These are unconditional local and deterministic claims. Existence of infinitely many consecutive-prime realizations as maximal runs follows **conditional on Dickson**.

## Uppering both exterior gaps together

Let O be the interior offsets obtained by cumulative sums of 2G, including zero and the rightmost inside offset A. Let D_L and D_R be the sums of the absolute-difference edge lists of G read from the two ends. All charges are multiples of m. Choose the exterior half-gaps L and R linked by

    R=L+(D_R−D_L)+S.

For L sufficiently large, the two arms subtract at every fold, so their final heights are L−D_L and L−D_L+S. Increasing L also increases R equally and gives arbitrary room above H. The only issue is choosing the common L modulo finitely many primes so that the exterior prime positions −2L and A+2R are legal and genuinely out of phase.

## A shared phase, not independent arms

For each odd prime p not dividing m with p≤|O|+2, pick one local shift b_p for which the inside offsets O avoid zero. This exists by interior admissibility. At that fixed shift each of the two new positions forbids at most one residue of L mod p, since 2 is a unit and R=L+constant. Thus there is a common L mod p for both wings. For larger primes the full tuple has fewer positions than p, so it cannot fill every residue and requires no constraint on L.

For p dividing m, the inside shift is the prescribed a, and its two new positions likewise forbid at most two L residues. At the prime 2 all offsets are even. To enforce maximality it suffices to ensure L and R are both nonzero modulo one factor of m:

- If m has a prime divisor p≥5, use that p. The two nonzero-gap tests forbid at most two more classes. Four forbidden residues cannot exhaust p.
- Otherwise m=3^e with e≥2. First choose a permitted L mod 3 using only the two exterior primality tests. There are three lifts modulo 9 of that residue, of which at most two have L=0 or R=0 mod 9. Keep one of the other lifts.

CRT combines all the restrictions on L. It allows arbitrarily large L while preserving them, hence the chosen seams follow without reflections. The shifts for the actual prime positions can now be combined separately: take the required a mod 2m, and at other screened primes take the selected shift. As in the [terminal-ramp construction](https://github.com/eliottcassidy2000/math/blob/881ee422dcbf2f1aeebedf8c33be6e2fc0705c90/research/gilbreath_terminal_minimum_fixed_seed_triangular_ramp_20261214.md), add distinct auxiliary primes larger than the whole diameter to force all unnamed intervening old positions composite. The remaining linear forms are admissible, so the conditional statement uses [Dickson in its usual affine-linear form](https://arxiv.org/abs/1405.2593). Positivity of actual prime positions can be ensured by taking sufficiently large translates.

## Two checks on the boundary

For the unit centered spike with k inside positions on each side, write d=k−1. Its positive-depth edge charge is read at indices t≤2d containing d bitwise. Put d=2^h+s, 0≤s<2^h. A qualifying t cannot have bit h+1: the smallest such t would be 2^(h+1)+d>2d. The lower h bits not used by d can be chosen freely. The exact number of positive-depth charges is therefore 2^(h−popcount(s)), so the common cost is m(1+2^(h−popcount(s))) in the unit-spike case. This recovers the two-charge dyadic case and prices all other lengths.

At m=3 the extra nonzero-gap check can exhaust the last available phase, and the exact width-seven spectrum above confirms this is a real exceptional modulus. At m=9 the argument works for every admissible interior even though no new prime factor was added: the extra digit already supplies a legal exterior phase. There is no implication about a prime-3 wall path reaching any of these seams.

Actual check at m=9: the consecutive primes 721451 | 721481, 721499 | 721529 have half-gaps (15,9,15). The two inside primes are 5 mod 18 and the exterior primes are out of phase; the rims both finish at height 6 without reflecting, then the seam is zero. This single example is unconditional and is not a verification of every prescribed height.
