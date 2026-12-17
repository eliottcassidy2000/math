# Optimal: 26 physical reads correct two errors on the 64-grid over every modulus

The [26–27 bracket](https://github.com/eliottcassidy2000/math/blob/99474162d466e9ce3c970bef4ad0caba6e011231/research/lonely-runner-64-grid-two-error-universal-physical-reads.md) closes at **26**. The earlier [26-read near bank](https://github.com/eliottcassidy2000/math/blob/ff9b3bd1842162ac0cc2afc1dc92c171a35bb866/research/lonely-runner-64-grid-two-errors-26-integers-except-ternary.md) missed a single mod-3 deletion. Replace its basis singleton [25] by the pair [11,19]. Keep all other reads.

    B = [[],[1,3,5],[5],[1,5],[11,19],[1,25],[61],[1,61],
         [3,5],[1,49],[53],[1,53],[9],[1,9],[45],[1,45]]
    L = [[17,21,23],[17,21,31],[7,13,15],[3,17,21],[15,23,27],
         [7,9],[7,13,23],[21,27,31],[17,25,31],[5,21,25]]

The rows are actual conjunctions of up to three physical guard reads: at coordinate i=0,...,15, a tuple g reads 1 iff every u in g satisfies 16 < u(2i+1) mod 64 < 48. All 26 rows are distinct.

**Certificate.** Using the exact replay of the 27-read proof with these B,L gives unit-pivot signs (+,+,+,+,+,−,−,+,+,+,+,+,+,+,+,−), hence B is unimodular. The transformed ten extra rows have maximum entry magnitude 41. For each deletion of four probes, let k be the number of missing basis probes. The surviving basis reads eliminate the other 16−k coordinates. For k=1,...,4 independently taking the gcd of the maximal minors of the residual extra block gives 1 in all 14,740 nontrivial deletion cases; another 210 have k=0. Thus **all 14,950** four-deletion matrices have an integer left inverse. Any two fault patterns of size at most two together discard at most four coordinates, so the decoder is unique over Z and every Z/MZ. Trying each proposed pair of bad locations and checking the exact surviving equations gives the decoder.

An independently rerun check, starting from the displayed raw bank rather than modifying the earlier transformed rows, found the same gcd-one certificate. The only replay change from the published 27-bank code is the arrays B,L and the expected checks: distinct=26, tests=14740, fails=[].

**Lower bound.** A universal bank works mod 2 and therefore produces a binary linear [length,16,at least 5] code. As shown in the earlier bracket, length 25 is excluded by shortening and then extending to an even [25,15,at least 6] code, using [Simonis's bound](https://doi.org/10.1109/TIT.1987.1057263). Padding excludes smaller lengths. This is optimal for the universal-modulus question, not a lower bound for exact integer-only decoding.

**How the repair was located.** Compute the weight-five binary words of the near bank. Replacing one physical row must keep a 1 on every weight-five word that lost a 1 at that row. The first two substitutions found in the physical intersection closure were [5] by [19,21] and [25] by [11,19]. The search stopped upon certifying the latter, which also separates the specific mod-3 pair; the exact minor audit checks that it introduces no new obstruction. This is compatible with the [local rigidity of the original 27-bank](https://github.com/eliottcassidy2000/math/blob/299d14a62ea28789bafe4e51f7bd594a79fd19fa/research/ramanujan-lonely-runner-64-grid-two-error-27-bank-local-rigidity.md): the near bank was already built far from that 27-bank. This settles a fixed-grid read budget, not the Lonely Runner conjecture.
