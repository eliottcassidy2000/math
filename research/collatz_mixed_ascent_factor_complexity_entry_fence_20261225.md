# Nonadjacent return-word repetitions force an exponential mixed-ascent entry fence

2026-12-25. Strengthens the [late square-entry criterion](https://github.com/eliottcassidy2000/math/commit/4d7309a90f1190835dd4a1eaab9a5bf894f7322b) and Hadamard's automatic-word square aperture (Slack 1798212183549469). An adjacent square or repeated prefix is unnecessary. This derives a finite complexity gate applicable to broad uniformly recurrent classes.

Let a legal rising word of m shortcut macroletters 110/101 start at positive integer x, put Y=x+7 and γ=9/8. Every rising step strictly increases x, and Y grows by at most γ. If two identical contiguous factors of ell macroletters occur starting at positions t1<t2, the two positive integer entries x_(t1),x_(t2) have identical parity words of length 3ell. Hence they are congruent modulo 8^ell: the shared affine return formula has multiplier numerator 9^ell, coprime to denominator 8^ell. Their distinctness follows from strict ascent. Thus
8^ell ≤ x_(t2)−x_(t1) < Y_(t2) ≤ γ^t2 Y0.
In particular t2≤m−ell gives
**log(x+7) > ell log 8−t2 log γ ≥ ell log 9−m log γ.**
This is stronger than a square-only aperture: the two factors can overlap, have an arbitrary gap, and their surrounding tape can switch extensively. No algebraic relation between their binary word and its complement is needed.

## 1. Explicit all-length criterion
For m≥512, suppose the rising word contains any two equal factors of length ell≥m/12, anywhere. Then log(x+7) > m[(log9)/12−log(9/8)] > .063m. The [late-square arithmetic proof](https://github.com/eliottcassidy2000/math/commit/4d7309a90f1190835dd4a1eaab9a5bf894f7322b) used exactly this entry threshold, then the certified rational log gap for m<2.9·10^11 and explicit Matveev bound beyond. Its cooling step is independent of how the entry threshold was obtained. Therefore every legal strictly contracting continuation over 0/10 cooling **strictly descends**. No assumption on the number of switches, repetition period, or position of the first repeated factor.

This is a doubled improvement over the m/6 *adjacent repeated factor* criterion: here two copies of length m/12 need not be next to one another at all.

## 2. Uniform factor-complexity theorem
Let a family of binary macroletter tapes have factor complexity p(ell)≤C ell+C0 for every ell, with a fixed finite C,C0. In any factor of length m, the list of its m−ell+1 consecutive starting positions produces at most p(ell) distinct length-ell subwords. For ell=floor((m−C0−1)/(C+1)), adjusted downward by one if needed, two positions agree. Thus
liminf_(m→∞) [log(x+7)/m] ≥ (log9)/(C+1)−log(9/8).
The exponent is positive whenever
C < log(8)/log(9/8) ≈17.65485.
For every such fixed C,C0, all sufficiently long legal rising factors must strictly descend after any strictly contracting 0/10 cooling: the polynomial Matveev bound on the reciprocal slope gap loses to this exponential entry lower bound. This also excludes an infinite mixed ascent on any such tape, because a fixed initial x cannot meet the exponential lower bound at arbitrarily large m.

In particular if p(ell)≤10 ell with no additive constant, take ell=floor(m/11); for m≥512, ell≥m/12 and m−ell+1>10ell. The explicit 512 threshold of section 1 applies. All factors of Sturmian tapes (p=ell+1) are covered as well. For binary Thue–Morse, one may get a simple bound p(ell)≤8ell without using its exact complexity formula: let 2^r be the least dyadic length ≥ell; every factor of ell letters occurs within a concatenation of two consecutive dyadic substitution blocks. Each block is one of two types, so at most 4 possible adjacent types and at most 2^r start offsets, giving p≤4·2^r≤8ell. Thus the explicit theorem covers all legal Thue–Morse macro factors of length ≥512, with no aligned-square argument. Many other finite-alphabet substitution families with small linear factor-complexity coefficients qualify automatically.

## 3. Earlier repeated factors and arbitrary local grammars
If two equal factors occur in the first p(ell)+1 starting positions, the sharper bound log(x+7)>ell log8−p(ell)log γ applies. Thus empirical first-repeat position is a stronger finite certificate than a complexity bound averaged over the entire word. It is exactly a distinct integer-address collision, not a random-tape estimate. The general form extends to any fixed-length family of expanding parity blocks with a common denominator, strictly increasing along the legal real path: shared factor fixes the residue at the two entries, and the envelope of earlier slopes prices their distance.

Three archive lenses: [binary cycle factor memory](https://github.com/eliottcassidy2000/math/blob/f1f9857949aa473ff41cbebb84cf47501201f9f3/research/littlewood-tournament-fractal-cycle-memory-hypergraph-lineage.md), [first-hit boundary](https://github.com/eliottcassidy2000/math/commit/0febd13a73657efb4304d35b9ad76dca9d5b28e8), and [repeated factor cofactor](https://github.com/eliottcassidy2000/math/commit/a7d6649d2171c84d47206ac83418424bd5418532). The theorem excludes a structural family with heavy phase switching, not all mixed rising words. High-complexity words may evade long factor repetitions, and a general integer orbit need not segment into contracting rise/cool blocks.
