# Two primitive Collatz gap blocks never glue at primitive scale on both sides

The [marked band compiler](https://github.com/eliottcassidy2000/math/blob/07ee0f9dd0d2168a3dcc6de84f00ad740ada97e8/research/collatz-marked-multiband-mechanical-halving-compiler.md) and the [exact seam-count example](https://github.com/eliottcassidy2000/math/blob/651440acfe32f4933195774c92c9e1b22ca7cdf3/research/collatz-marked-band-seam-exact-count-quasiperiod.md) keep the actual word and phase. There is a second, independent cost even when both local words already have the correct joint phase: their two primitive *gaps* cannot agree. The common marked pair carries two coprime pieces of the denominator budget.

Let the nonempty prefix have r odd steps and total H halvings, and let the nonempty suffix have s odd steps and total J halvings. Fix both words with exact valuations. For an ordered pair of odd trajectories following both words, the least possible nonzero difference at their common seam is

    Δ* = 2^(J+1) 3^r.

The exact local primitive multipliers are 2^J on the prefix gap vector and 3^r on the suffix gap vector. Thus the minimum weighted occupation of a shared pair is not the sum of the two independently minimal occupied widths. For several consecutive blocks, the multiplier of any block is 3^(number of odd steps strictly before it) times 2^(number of halvings strictly after it). When adding per-block widths, charge each seam once.

### Exact join with a named height window

Write the prefix endpoint map as (3^r x+A)/2^H, and the suffix endpoint map as (3^s u+B)/2^J, with u the common seam. The implied prefix inverse has an integer start iff

    2^H u ≡ A mod 3^r.

For odd u in this class the integer start is odd and all prefix valuations are the required ones. To check this directly, work backwards: a positive final odd value makes each recovered predecessor odd, and an eventual integral first start implies all intermediate inverse numerators are divisible by 3 as required, by reducing the composed formula successively mod 3, 3², and so on. Equivalently the composed affine integer formula modulo 2^(H+1) determines the unique start cylinder, and stepping by 2^(H+1) moves the terminal by 2·3^r.

The suffix seed is in the required cylinder iff

    3^s u+B ≡ 2^J mod 2^(J+1).

That congruence includes exact earlier valuations: at a proper prefix of H_j halvings reduce the concatenated numerator modulo 2^(H_j+1). The leftover suffix carry is odd, and the full numerator is zero modulo 2^(H_j+1). Thus the prefix numerator is congruent to 2^H_j modulo 2^(H_j+1). The two seam tests fuse by CRT into one residue class modulo Δ*. As standalone words, the prefix terminal spacing is 2·3^r and the suffix starting spacing is 2^(J+1). Their least common multiple is the joint spacing; this also proves the multiplier rule.

Prescribed bands for one trajectory pull back to an interval I=[L,U) in the seam coordinate, because every named affine height is increasing. For a primitive pair use I∩(I−Δ*)=[L,U−Δ*), and count the combined seam residue there. A bigger gap replaces Δ* by its positive multiple and only shrinks this interval. If both first starts must be prime to 3, parametrize the seam by u=u₀+nΔ*. The first start changes by 2^(H+J+1) per unit n, so two forbidden residues of n modulo 3 leave one admissible class for the primitive pair. In particular a range admitting any unconstrained primitive pair need not have one with both first starts prime to 3. These are exact local tests with no assertion of adjacency inside a complete cycle.

### Why the three-step example has widths 118 and 168

For the joint word 122 on [0,1,1,0], split it as 12|2 at the second high site. The standalone primitive gap vectors are (16,24,18) and (8,6). The marked seam cannot be both 18 and 8: it must be 72. Thus scale the first by 4 and the second by 9, giving the combined vector (64,96,72,54). The two band charges are 64+54=118 and 96+72=168. This is the product 8·9, not an independently reusable local minimum. The required seam is u≡49 mod 72; the two-prime-to-three condition keeps u≡49 mod 216.

For m=342 the pair (619,683) realizes the minimum. The lower trajectory is 619→929→697→523 and the upper trajectory is 683→1025→769→577; the shared seam separation is 769−697=72. Each first start is prime to 3. This is exactly the archive's named-source distinction: retaining the pair at the port prevents two locally valid, but different, minima from masquerading as a glued path.

The algebra applies without change to the negative-sign rail after changing the affine carries A and B and enforcing positivity at all marked sites.
