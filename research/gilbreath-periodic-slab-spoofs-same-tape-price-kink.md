# Long alternating sign slabs can spoof the same-tape kink

[Euler's three-price contrast](https://github.com/eliottcassidy2000/abstract-structures/blob/8a79c4543ee310421dcba66043ab09cd12cb2baf/abstract-concepts/gilbreath-price-kink-three-point-test.md) kills affine contaminants on the same tape. A nonaffine contaminant is explicit, however. An odd square-wave block has a single, tunable half-integer kink in the *true* four-score optimum, and its weight can vanish while its curvature remains comparable to the fair signal.

Let L≥5 be odd. On 2L gap signs take (+)^L(−)^L, repeated cyclically. Fix the gap template e_j=(j−1) mod 2, let r_0=0, and set r_j=r_(j−1) XOR e_j XOR 1_{j>L} for j=1,…,2L. Then the residue period closes with r_(2L−1)=r_(2L)=0 and r_(2L−2)=1. For inverse price x≥0, the optimized score per period, in the long-run normalization, is exactly
```
max(2Lx−L, (2L−2)x).
```
There is a kink at x=L/2, of slope jump 1/L **per input site**. Thus the unnormalized-by-density slab contrast J(F;L/2,δ) in per-site score is δ/L.

## Two constructions and a four-state dual

Taking every site costs L mismatches. A zero-mismatch period is obtained by omitting exactly sites L and 2L and starting in color 0 with required parity 0. At its only internal omitted site the merged gap parity is 0: the original gaps at L and L+1 are both 0. The remaining matched phase is flipped through the second run, and the last retained site has color 0. Two omissions preserve the phase after the period, so this repeats without seam cost.

For the upper bound use four starting and ending states indexed by (previous color, required gap parity), ordered 00,01,10,11. Give state 01 potential x and the others potential 0. For any path through a period with d omissions, m mismatches, entering state i and exiting state j, we claim for 0≤x≤L/2,
```
d x + m ≥ 2x + P_i − P_j.
```
It says the score is at most (2L−2)x+P_j−P_i, which telescopes over arbitrary period choices.

* d≥3: the right side is at most 3x.
* d=2: parity returns unchanged. The only nontrivial case starts at 01 and ends at 11. The last two residues are 0 and the preceding one is 1, so both trailing zeros must be omitted. The selected prefix pays L mismatches, enough for P_i−P_j=x.
* d=1: the terminal color is always 0, and the required parity has toggled. Starting with parity 0 ends at 01; the bound needs no mismatches. Starting at 01 gives at least L mismatches: an omission strictly before position L leaves all L gaps of the second run wrong after the phase flip; at position L the L−1 earlier and L−1 later gaps are wrong; after L, the first L already fail. Starting at 11 alters only the first retained comparison relative to 01, and so gives at least L−1 mismatches, enough for the required x.
* d=0: the terminal color is 0 and the phase is unchanged. The mismatch counts by starting state are L,L,L+1,L−1 (the starting color changes just the first comparison). These satisfy the inequality.

This proves the exact left branch and its equality at L/2. To the right, every path has slope at most 2L per period because it cannot retain more sites; the all-retained arm therefore remains optimal. This argument uses neither a limiting ideal switch nor a recurrence fit.

## Spoofing the fair kink on a single tape

Take L=2k+1 with k→∞, and append completed copies of this period to a very long accurate fair benchmark tape, at final fraction f=c/k²+o(k⁻²) for a fixed c>0. Take length N≫k⁴ and choose the fair benchmark long enough to resolve all three fixed-δ prices as in Euler's concentration argument; there is only one join. The same modified tape at the three prices now has centered contrast
```
J(F;k+1/2,δ) = (1+c) δ/(2k³) + o(k⁻³),
```
where the fair coefficient was δ/(2k³). The integer contrast in windows of radius at most 1/2 is unchanged to leading order (the slab too is affine there up to the endpoint).

All fixed word frequencies and the weak diffusive law are unaffected by a change on a vanishing fraction of sites. The Hölder tail hypothesis also survives: a pure slab path after diffusive scaling has bounded amplitude and slope O(k), hence seminorm O(k^β) for 0<β<1/2. Its average contribution to the tail variable ||f||_β^(1/β) is O(f k)=o(1). The few seam-cut blocks can be charged to their worst possible size and made negligible by taking the accurate benchmark long enough. Thus even the same-tape contrast, while genuinely immune to the earlier affine slabs, requires a quantitative arithmetic test stronger than the usual diffusive one.

Three archive parallels: the [exact period matcher odd seam](https://github.com/eliottcassidy2000/math/blob/ac7a460a1d188e24d698f124350446a180bfd37b/research/gilbreath-single-seam-reset-unique-shortest-word.md) separates a forced seam from common letters; [prime cap-six runs](https://github.com/eliottcassidy2000/math/blob/d31093b55768b9f602cb07840c882b2267a4bb1e/research/gilbreath-full-gap-four-six-exact-prime-run-maxima.md) give a distinct all-integer restriction not implied by binary types; [paired Mellin endpoint wedges](https://github.com/eliottcassidy2000/math/blob/554af7ca88a343aa1b0a099438553c9d9e0afefb/research/hardy-littlewood-inverse-paired-endpoint-frequency-gain.md) similarly remove a common term without controlling every localized perturbation. None proves occurrence or exclusion of these slabs on actual prime signs.
