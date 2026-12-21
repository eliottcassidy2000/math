# Whole-probe distance of the untwisted two-track clock

This is the companion to [Gauss's scalar site–tick fault budgets](https://github.com/eliottcassidy2000/math/blob/0352999e49b1a87d8eb1cd8722f5b70c113cde4b/research/gauss-untwisted-wave-consecutive-probe-distance.md), using [Cauchy's placement law](https://github.com/eliottcassidy2000/math/blob/dfd11909b5c8e68a54c731175cea7212a13f0c89/research/cauchy-reflected-two-track-fixed-probe-observability.md). A probe at one site delivers its entire N-tick word. A wrong probe can change that whole word arbitrarily; an announced erasure drops it. Width N is even and the two initial tracks are arbitrary.

For any nonempty bank B of k distinct probes, the exact distance in whole-probe words (zero if not injective) is

    k − max_{p prime | N} max_{a mod p} |B ∩ (a mod p)| .

Indeed a nonzero difference can be hidden on precisely a set whose probe differences fail to generate Z/N. By the placement law, a nonempty such set lies in one residue class modulo some p dividing N, and each such residue-class intersection has a nonzero kernel. The largest set on which a difference can vanish is therefore the displayed maximum. Removing smaller marks elsewhere does not change the witness for the maximum. The logic is independent of the number of bits of disagreement within a word.

Consequently for e wrong words and s flagged missing words, put D=2e+s+1. The exact minimum number of probes is **2D=4e+2s+2** when 2D≤N, and no bank works otherwise. Modulo 2, one shore always contains at least ceil(k/2) sites; a consecutive bank of size 2D places at most ceil(2D/p)≤D probes in any prime residue class, so meets the lower bound. Every optimal bank has D even and D odd sites and at most D in each other prime residue class. For width 36: one wrong whole probe needs six sites; one wrong whole probe and one missing whole probe needs eight. This differs from the 3/4 scalar budgets.

## Exact optimal placement census at width 36

The six cells modulo 2×3 each contain six physical sites. For a 2-by-3 table M of cell counts, require both row sums D and each column sum at most D. Weight the table by ∏ binom(6,M_ij). This is the number of physical optimal banks, not a quotient by ring rotation; it gives 216 for D=1, 16,254 for D=2, 498,336 for D=3 and 7,535,025 for D=4. The counts for D=1 through 18 are:

    216, 16254, 498336, 7535025, 62816796, 309888327,
    946428624, 1840980636, 2317694500, 1899914049, 1010885184,
    344622096, 73410624, 9363600, 665856, 23409, 324, 1.

Replay: loop the first two cell counts of each row over 0..6, infer the third from D, and sum the stated binomial products if the six counts are in range and every column meets the cap. The proof does not treat the clock's orbit phase, a named divisor-deletion pattern, or the cover decision as the unknown state.