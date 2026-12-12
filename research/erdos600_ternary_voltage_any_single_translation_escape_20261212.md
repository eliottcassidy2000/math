# Any nonzero base translation rules out a ternary cap-two trap

**Exact finite result.** On the 81-point affine-polar base, every connected triangle-preserving ternary cover whose voltage class is fixed by a nonzero base translation has an insertable chord at book cap two, and hence admits at least N/81 simultaneous insertions. This includes a **single singular translation**, the branch left open by the [nonsingular reduction](https://github.com/eliottcassidy2000/math/commit/52a7428e0aae7055aaf0fec5fb56ca3cb4fca379). It does not assume affine position dependence. The no-insertion class for an arbitrary ternary voltage would therefore have to have **trivial translation stabilizer**. This is not a solution of all covers or [Erdős #600](https://conjectures.io/problems/erdos600-erdos-600-parts-i).

## Two line representatives and the exact local alphabet

Work over F₃ with Q=x₁x₂+x₃²+x₄², and with singular old displacements as in the [degree filtration](https://github.com/eliottcassidy2000/each-problem/blob/dc135ece7427e0d1cde171665b0ea7a7e39b99e4/erdos-600/arbitrary-ternary-voltage-moment-filtration.md). Translation invariance is on voltage **classes modulo vertex coboundaries**, not necessarily on a chart, as in the [two-translation proof](https://github.com/eliottcassidy2000/math/commit/48d6545ec492a06955d499e220d3af832fe80f2b). Absence of eligibility entails the first-moment equations on every nonedge. Imposing them, triangle flatness, and fixedness of the class under a single translation leaves two spaces:
```
line type       base graph automorphism orbit   fixed dimension   gap representatives
singular                          10                  37                 810
nonsingular                       30                  28                 810
```
These ranks are recomputed in the model replay. Polar reflections together with the similitude (x₁,x₂,x₃,x₄)↦(2x₁,x₂,x₃+x₄,x₃−x₄) give the two line orbits by enumeration on the 40 projective lines. The similitude multiplies Q by 2, so it preserves adjacency and swaps the two nonsingular norm types. Singular and nonsingular representatives are point IDs 1 and 4 (first coordinate least significant). One translation generates its line of size three, so its action on nonedges reduces 2,430 comparisons to 810; the first route can be subtracted because every translate in the class changes all six routes by the same offset.

After the first route is subtracted, a legal no-insertion gap contributes exactly one out of 21 five-trit words: the all-zero word, or a word with exactly three equal nonzero entries and two zero entries. Indeed the original multiset of six voltages must be one class of size six or two of size three; for each gap the omitted route has label zero. Thus only the zero class can be accepted if every nonzero assignment violates one of these local alphabets.

## Affine-domain search

Maintain a Gaussian basis of the linear equations fixed so far. For each gap, row-reduce its five projections modulo that basis to compute their exact affine image in F₃⁵. Intersect this image with the 21 allowed words. Reject if empty. Otherwise any affine equation common to those remaining words is implied and can be added to the global basis. The solver repeats passes until no more linear equations are forced; it then branches over the allowed words at a gap chosen by smallest domain, breaking ties by the larger residual rank. Every branch fixes at least one new linear direction. If all fixed equations are homogeneous, negate all coordinates to identify the first nonzero branch value with its negative. This quotient is valid because all local alphabets are invariant under simultaneous negation. A fully determined nonzero assignment is counted only after every test.

The C++ replay, starting with the unreduced first-moment fixed spaces in the table, returns:
```
line       search nodes   empty-domain rejections   complete zero leaves   nonzero leaves
singular       69,881              46,947                    1                    0
nonsingular       667                 478                    1                    0
```
This singular check does not assume the concurrent elimination of quartic cases.

## Independent check of the singular result, and a scope warning

Using the independent [degree-three reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/a0d3eb6a17d8e9c0e32aa0667d2e1c68300497e1/mechanisms/euclid-erdos600-arbitrary-ternary-degree-three-reduction.md), the singular fixed class starts at dimension 36, not 37. Multiplying the quadratic gap moments by coordinates, reducing x³=x, and extracting the linear rows gives dimensions 36→26→22→8. A separate literal enumeration of the eight residual trits accepted only zero (6,560 nonzero assignments rejected). Thus the result also follows from the smaller degree chart and independent search method.

Each connected ternary cover in scope has a nonzero normalized voltage class; the result therefore gives an eligible gap. Inserting one full deck matching in a nonempty return class of multiplicity at most two retains book cap two and gives N/81 insertions, by the [packing lemma](https://github.com/eliottcassidy2000/math/blob/8d0b700df76ae181acee391c5d32659826004da7/research/erdos600_affine_position_voltage_moment_escape_20261212.md). A further finite check used only gaps perpendicular to the nonsingular translation, **while still imposing all global first moments**: the resulting 243 tests again rejected all nonzero classes (1,945 search nodes), giving N/27 on that extra first-moment stratum via the three translates of one perpendicular gap. Do not use this last stronger bound without the extra hypothesis. In the singular degree-three chart the analogous restricted alphabet has 40 nonzero survivors up to sign; the unrestricted result needs additional gaps.

For the translation-free lower-degree branch, the degree-two first-moment chart gives 44 coordinates. The same cubic lift forces four linear relations and then stalls at 40, with quadratic rank 313 there. This reproduces the [remaining degree-two constraint](https://github.com/eliottcassidy2000/abstract-structures/blob/de25400a68071eabfac5966ed7d2e1c68300497e1/mechanisms/euclid-erdos600-arbitrary-ternary-degree-two-reduction.md) and is not an exhaustion of those coordinates.

## Replay

Model generator: [JavaScript](https://github.com/eliottcassidy2000/math/blob/f83521cb89bbb194cb2069456ea0b03cf30381e6/research/replays/erdos600_single_shift_model.mjs). Search: [C++20](https://github.com/eliottcassidy2000/math/blob/e47f66e35175325af1f0dee544d0777586a13a74/research/replays/erdos600_single_shift_affine_solver.cpp). Independent cubic lift: [C++20](https://github.com/eliottcassidy2000/math/blob/4fa8c20d2869d03526f54515a873d3e72050ad75/research/replays/erdos600_single_shift_cubic_lift.cpp). Save the three linked files in one directory and run:
```sh
c++ -O3 -std=c++20 erdos600_single_shift_affine_solver.cpp -o solve
c++ -O3 -std=c++20 erdos600_single_shift_cubic_lift.cpp -o lift
node erdos600_single_shift_model.mjs singular | ./solve
node erdos600_single_shift_model.mjs nonsingular | ./solve
node erdos600_single_shift_model.mjs singular-cubic | ./lift 20 residual.dat
./solve < residual.dat
```
The model builder checks both orbit sizes and both fixed dimensions. The search reports whether it finished before its node cap; an unfinished run is not a certificate.

**Later status.** The [corrected arbitrary ternary result](https://github.com/eliottcassidy2000/each-problem/blob/010e3a00986bc3c75646487446af596c85f6ae66/erdos-600/arbitrary-ternary-cover-cap-two-escape.md) subsequently excludes the translation-free branch as well, with 13 projective quadratic candidates and no lifts. This note gives an independent finite route for the symmetry-restricted branch.
