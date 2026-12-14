# Gilbreath: a half-integer quotient detects binary prime-cliff seams

2026-12-14. Extension of [Euler's two orientation marks](https://github.com/eliottcassidy2000/abstract-structures/blob/9c72f2593b8d0185aaa60705a0b18c25982dbefc/cards/marked-ray-escape/gilbreath-mod-three-seam-without-dominance.md). The modulo-three mark separates zero from one once a seam is binary. To decide **whether it is binary**, there is an orientation-free lower-height comparison. No dominance assumption, no probability model.

## 1. The exact quotient on each named boundary

Fix an integer m>=2. For x=mq+s with 1<=s<m, keep the coarse coordinate Q(x)=q+1/2 and the fine slot s. Folding at a multiple ma gives

    Q(|x-ma|)=|Q(x)-a|.

Indeed, in a cell q>=a, the output has coarse index q-a and unchanged slot s; in a cell q<a, it has coarse index a-q-1 and reflected slot m-s. Folding never touches a cell-boundary point: the fine slot is nonzero. The full integer transport is therefore a half-integer fold followed by one possible reflection of a slot, and the branch decision uses only the half-integer coordinate. In particular the real midpoint of the cell, not its floor, makes the coarse comparison a literal absolute difference.

Consider the whole half-gap cone with input (L,u_1,...,u_k,R), where each internal u_i is a multiple of m and the exterior entries L,R are not. Replace it by

    (Q(L), u_1/m, ..., u_k/m, Q(R)).

All internal cells of the smaller cone are the exact old internal cells divided by m. All cells on either named boundary, up to but not including first meeting, are the exact midpoints of the corresponding cells of the old boundary. This follows inductively from the fold formula. Let V be the smaller cone's apex and W the old apex. V is an integer: at the seam it compares two half-integers. If that comparison used coarse midpoints U_1,U_2 and fine slots s_1,s_2, then

    V=|U_1-U_2|,
    W=|m(U_1-U_2)+s_1-s_2|,
    |W-mV| <= m-2.

So whenever V>=1 one has W>=2, for **every** m and arbitrary surviving nonzero slots. When V=0 the seam is W=|s_1-s_2|.

For m=3 all surviving slots are 1 or 2. Consequently **W≤1 if and only if V=0**. This holds for every maximal same-class prime run mod 6, with both adjacent primes >3. It also holds at m=2, where W≤1 forces W=0. For m≥4 with complementary initial slots s,m-s, the fine orientation matters on V=0 unless |m-2s|≤1: identical final slots give W=0, and distinct ones give W=|m-2s|. This condition says exactly that the complementary slots are the central cell slot(s). For example at m=4 the allowed modular cone (5,4,3) has coarse seam zero but integer seam two; a reduction that trusts coarse zero at all moduli is wrong.

## 2. The smallest observable depends on the question

At m=3, the coarse equality is the complete binary-height test, even if the fine orientation marks are not retained. When equality holds, the two marks' XOR is the exact 0-vs-1 test, as Euler proved: the initial slots are complementary, so they agree after the folds exactly when one side reflects an odd number more than the other. If the question is only “binary or not,” those reflections can be forgotten; if the question is the exact bit once binary, the two labels can be combined to one XOR.

To remove fractions, double only the normalized cone. Its two outer seeds are 2 floor(L/m)+1 and 2 floor(R/m)+1, and its interior seeds are the even numbers 2u_i/m. A binary mod-three seam is therefore exactly a **zero-apex test on a cone with two odd ends and an even interior**. This is the precise graph operation: replace the fine slots in each unit interval by the unique midpoint, fold the two named routes over integer vertices, and retain a separate cut mark only at reunion. It is a seam result, not a homomorphism of absolute differences between arbitrary pairs of nonmultiple inputs.

## 3. Actual-prime guards and finite checks

Two smallest illustrative types from actual primes:
- 19,23,29,31 gives half-gaps (2,3,1), coarse seam zero, old seam one.
- 79,83,89,97 gives (2,3,4), coarse seam zero, old seam zero.
- 317,331,337,347 gives (7,3,5), coarse seam one, old seam two (coarse nonzero does not say the integer seam is divisible by three).

As a finite check, enumerate odd primes from 5 through 2,000,000, break at changes of residue mod 6, and retain all runs of length at least two with both exterior primes present. It gives 38,073 marked cones; 14,912 original seams are binary, of which 6,086 are zero. On all these cones, the doubled chart has apex zero exactly for the 14,912 binary seams. This finite check is not used in the proof.

The [paired-boundary count](gilbreath_modular_run_boundaries_almost_all_short_intervals_20261214.md) supplies many eligible marked runs, including those of growing length. It does not guarantee zero-apex in their reduced cones or restrict their landing addresses near the prime-3 wall. A marked intersection with the existing high-spine budget is still needed. The compression is useful here because it removes one full layer of the seam question without assuming that unweighted residues or local height caps determine the answer.

Archive draws (proof moves only): [lawful resets](https://github.com/eliottcassidy2000/math/blob/03a1583fd7e1fbb725931935be88aa556585fd13/05-knowledge/results/session246_unifying_principles_20261110/bridges/RESET_PRINCIPLE.md) insist that a quotient intertwine every next transition, not just count final fibers; [aliquot fixed lifts](https://github.com/eliottcassidy2000/math/blob/03a1583fd7e1fbb725931935be88aa556585fd13/05-knowledge/results/aliquot_fixed_lifts_20261201/README.md) separate a coarse shape from the independent choice of a lift; the [3-adic greedy inverse](https://github.com/eliottcassidy2000/math/blob/03a1583fd7e1fbb725931935be88aa556585fd13/05-knowledge/results/collatz_mod6_20260917_three_adic_g_map.md) prompted the explicit distinction between the letter that selects a branch and the residual slot transported by that branch. Unlike the earlier [selectable-alphabet fold quotient](gilbreath-sparse-fold-canonical-signed-residue-quotient.md), this quotient applies to the actual predetermined left and right driver words, which can differ at every step.
