# A Pell norm certifies an exact two-cell divisibility run

This joins [Hadamard's 215-seed Pollock orbit](https://github.com/eliottcassidy2000/math/blob/7ce381bf4831b4dda40b1eade1950582823004b4/research/hadamard-pollock-nonpaired-pell-fcc-outside-affine-atlas.md) and [Riemann's frozen-seven phase](https://github.com/eliottcassidy2000/math/blob/751516b23d1ff09f090c9d0f8c40e4bca260ccec/research/riemann-pollock-pell-frozen-seven-and-independent-clocks.md). The new result is a simultaneous *integer gap-array* read on exactly the same orbit. No assertion about consecutive primes follows.

Let (k,L) start at (43,157) and iterate the matrix ((241,66),(880,241)), with iteration j starting at zero. It preserves 40k²−3L²=13; both coordinates are odd and grow. The norm gives 3k<L<4k and L>2k+9 for k≥43, and hence the increasing five shifted witness indices are
`((11k−L)/2,(9k−3)/2,(9k+3)/2,5k,(11k+L)/2).`
Here the first expression is the negative FCC offset paired with the largest; these are not claimed to be primes. Their gaps are ((L−2k−3)/2,3,(k−3)/2,(k+L)/2). Apply unsigned adjacent differences twice to these four gaps. The two cells are
`A=(L−3k)/2, B=(L−k+12)/2,`
with B−A=k+6. Strict inequalities above, and k≥43, fix all the comparison signs in this calculation.

An odd prime power p^a divides both cells iff k≡−6 and L≡−18 modulo p^a. Substitute this point into the invariant norm: p^a divides 40·36−3·324−13=455=5·7·13. This is an absolute integer certificate, not an asymptotic equidistribution argument. The finite orbit replay gives:
- modulo 5 the target occurs exactly at j≡3 mod 5;
- modulo 7 exactly at j≡0 mod 3;
- modulo 13 it is absent from the six states.

In the first two cases the smaller of the two valuations is exactly 1. The two divisibility runs occur simultaneously exactly at j≡3 mod 15. The smallest case of the modular fingerprint is already visible at the seed: the two cells are 14 and 63. Their shared prime is 7, even though the paired Pollock norm there is not divisible by 7.

## The shared phase changes the conditional law

The paired quadratic norm for root 5k is (25k²+5)/6=5(L²+7)/16, by substitution from the Pell invariant. On the 7-run phase j≡0 mod 3, it is a 7-adic unit; the Pollock obstruction at 7 is instead exactly j≡1 mod 3. At 23 the odd-valuation test lies on j≡0 mod 3, and on that phase the paired norm divided by 23 has uniform successive base-23 digits by Hadamard's unit-derivative lift. Thus conditional on the 7-run, **none** is excluded by the 7 pairing test, but exactly **23/24** are excluded by the 23 pairing test. The same conditional rate holds if we further require the 5-run: its period 5 is coprime to every 23-lift period. By contrast the 5-run alone leaves the combined 7-or-23 exclusion rate unchanged at 47/72, since its period is coprime to 3·23^a for each finite a. The discarded valuation tails tend to zero. Do not multiply marginals on the shared mod-3 phase.

## Three transfers with different scopes

1. The [programmed Newton-moment atlas](https://github.com/eliottcassidy2000/math/blob/4d4a5676bce91f2ad2f778018adf1b2edab4bad9/05-knowledge/results/simplex_tournament_mod18_20261205/INTEGER-REPRESENTATION-ATLAS.md) retains signed moments of a replacement. Here retaining signed gap forms similarly gives an invertible two-read map modulo odd numbers, instead of just counting divisible cells.
2. The [Markov carry seam](https://github.com/eliottcassidy2000/math/blob/884cd561ee0c6cf87e3690ee122d0b09b8730edf/research/weil-gilbreath-markov-carry-overlap-and-seam-correction.md) has a nonproduct correction from a shared connecting state; here the exact replacement for that state is the common mod-3 phase, and coprime clocks really are independent.
3. The [actual-prime modular wedge](https://github.com/eliottcassidy2000/math/blob/4d4a5676bce91f2ad2f778018adf1b2edab4bad9/research/gilbreath_modular_run_boundaries_almost_all_short_intervals_20261214.md) propagates a single exceptional boundary input by sign alone. This synthetic example prices *two* simultaneous divisibilities with an integral norm after checking the signs. The transfer test for actual prime data is to find what, if any, orbit invariant replaces the Pell norm after conditioning on a sign chamber; that is not supplied by the local prime wheel or by this construction.

Replay: check both exact cells and all two-cell prime-divisibility tests for the first 240 states and all 95 odd primes ≤503 (22,800 cases). Equality of positive shifted cubic sums comes from the pinned Pell orbit, not from this modular calculation.
