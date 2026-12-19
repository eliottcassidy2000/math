# Five available reads are the first obstruction to nested optimum multicovers

This sharpens the [six-read tetrahedral counterexample](https://github.com/eliottcassidy2000/math/blob/0386099da78a379d60d7eaf4514635fb7222f766/research/littlewood-six-mask-nested-bank-obstruction-k4.md) to five available reads. Fewer than five never obstruct nesting, regardless of the number of masks; with exactly five, at least six masks are necessary.

Let the six masks be the edges of K4. Four available reads are its four triangles, and the fifth is the star at vertex 1. A read serves precisely the edges it contains. Each edge is served twice by the four triangles; any triangle pair misses the edge between its omitted vertices. The unique optimal one-cover is the star and the triangle opposite vertex 1. Demand two needs four reads by total incidence (12 demands and three per read). The four triangles form its unique optimum, since replacing one triangle by the star would leave some edge short: every edge had exactly two covers, and the star is not any triangle. Keeping the star in an upgrade therefore costs all five reads. Demand three is infeasible. This is a combinatorial bank, not a prime-window realization.

## Minimality

Let c_r be the minimum number of reads at common demand r. Wherever both are feasible, c_(r+1)≥c_r+1: deleting any one read from an optimum at demand r+1 still meets demand r. If a universal read exists, it can be included in every optimum by replacing one of its reads, and the cost with it present is one plus the minimum for demand r−1 on the remaining reads.

Without a universal read, c_1≥2. An increase of optimal size by one always allows nesting backwards by deleting any read. An increase ending at the entire set cannot obstruct nesting either. With at most four available reads these cases exhaust the transitions, by strict growth. If a universal read exists at five, remove it and reduce to four.

With five reads and no universal one, the only transition that skips a size without reaching the entire set is 2→4, necessarily demand 1→2. Any later feasible optimum uses all five. In a four-read two-cover witnessing failure, none of its six pairs can already be a one-cover. Each of those six pairs therefore misses some mask. Each mask, because this is a two-cover, can be omitted by at most two of the four reads and hence cannot witness failure of two different pairs. At least six masks are needed, and the tetrahedral example attains this bound at the minimum number of reads.
