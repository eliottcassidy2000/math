# Square blocks amplify the online erasure penalty exactly

In [Kaczynski's legal-pair matching game](https://github.com/eliottcassidy2000/math/blob/cf614e08d645be62bc9912f0b38b0fe6bfd27acc/research/gilbreath-erasure-forests-cycles-and-adaptive-matching-game.md), let the graph be m disjoint copies of C4. Supply enough private reads that every site is incident to at least e+1 available reads. The static minimum matching number after at most e predeclared deletions is

    min_D nu(m C4−D) = 2m−min(floor(e/2),2m).

For the online guarantee, after a first erased edge use the leaf rule on the remaining path; after a first success test the opposite edge. A local spend of 0, 1, 2, 3, or 4 erasures therefore guarantees 2, 1, 1, 1, or 0 pairs, respectively.

**All-budget formula:** writing e'=min(e,4m), the guarantee is
    f(m C4,e)=2m−min(e',m)−floor(max(e'−m,0)/3)
when e'>=m, and 2m−e' below m. Equivalently the losses cost one erasure for the first in a square and three additional for the second. The lower guarantee follows from the local strategy just stated. The opposing strategy in each square decides at the first queried edge whether to suppress all four edges, or to accept the first pair and erase its opposite, or to allow both. It allocates the prechosen loss levels among squares; interleaving cannot change the local cost. Erasing all four is a sufficient upper cost for suppressing any successful pair; private probes do not invalidate the matching-game argument.

For the static version, deleting at most one edge preserves a perfect matching, two adjacent deletions leave a maximum matching of size one, and all four deletions are necessary for matching number zero. Losses therefore cost two erasures per unit.

In particular, at e=m the online cost in total attempts is 4m (four sites per square, plus m erasures, minus m pair successes), while the static-erasure guarantee corresponds to 3m+floor(m/2) attempts if the locations of erased pair reads are given in advance and the same e attempts are charged. The online penalty in pair savings is ceil(m/2), hence unbounded. This is a statement about the observer game, not about physical prime realizations.
