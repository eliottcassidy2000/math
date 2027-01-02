# Alternating cycles forced by the five coordinate matchings

**PROVED under the hypotheses of [WITNESSES](WITNESSES.md).** Use its one placement for all charts, an alternative distinct from the labeled reference, and the bound of six lost contacts per exterior site. Call a site visible when its exact Cassidy reading changes.

In **every** such comparison there are at least **1,162 visible centers on at least 21 of the 53 branches** with this property. Three of the five outside coordinates can be chosen at the center so that **each** of their three pairs has a fully visible alternating cycle of length 4, 6 or 8. The coordinates are the target branch and the four erased-branch addresses. The choice of three may vary with the center.

Counting by visible center, unordered coordinate pair and cycle, there are at least **9,296** fully visible cycles of these lengths, including at least **4,648** using just the four erased addresses. These cycles belong to the bipartite comparison of the six lost and six gained neighbors. An edge here means equality of one coordinate. A cycle of length four here is compatible with girth five of the underlying Moore graph. The assertion still has content when every moved site loses six contacts, so there are no five-to-six matchings of 46 to inspect.

## The budget of hidden incidences

Keep $n=2968$, and let $x,u$ count five-loss and untouched sites. Let $m$ count all sites with unchanged readings, including the untouched sites. The [degree-six cut](../cassidy_peaks_20261230/FORTYSIX.md#two-global-inequalities) gives $x+6u\le210$. Before dropping the favorable terms in [the sum over stars](WITNESSES.md#summing-exceptional-stars) one has
$$
       46m\le 18n/5-11x/10+(212u-6|T|)/5+68
                \le 18n/5-11x/10-58u/5+68 .
$$
Here $T$ is the moved boundary of the untouched sites, of size at least $45u$. In particular $m\le233$.

There are at least $n-x-m$ visible six-loss centers. At such a center $v$ write $r_v$ for the number of invisible sites among its twelve lost and gained neighbors. Only moved sites can count, and each can contribute at most twelve times over all centers, so
$$
              \sum_v r_v\le12(m-u).
$$
Hence at least
$$
        n-x-m-6(m-u)\ \ge\ 1162
$$
centers have $r_v\le1$. The last inequality is an integer minimum over the displayed budgets, reached in the relaxation at $(x,m,u)=(210,228,0)$. Each branch holds only 56 centers.

## The parity comparison

Number the two six-sets at a center independently. Each of the five coordinates gives a bijection from losses to gains by [the local coordinate criterion](../cassidy_near_zero_20261229/LATIN.md). These are five disjoint perfect matchings since two distinct sites cannot share two coordinates. Changing either numbering may reverse all five permutation signs together. Agreement of signs is intrinsic.

Two maps of the same sign have relative permutation an even derangement of six letters. Its cycle lengths are $(2,4)$ or $(3,3)$. Equivalently, superposing the two perfect matchings produces two vertex-disjoint alternating cycles of lengths $(4,8)$ or $(6,6)$. A hidden neighbor can spoil at most one. At a center with $r_v\le1$, choose any three maps of the majority parity. This proves the simultaneous assertion.

There are at least $\binom32+\binom22=4$ same-sign pairs among all five, and at least two among the four erased addresses. Summing over **all** visible six-loss centers gives at least
$$
       \sum_v 4(2-r_v)_+\ \ge\ 8(n-x-m)-48(m-u)\ \ge\ 9296
$$
cycles, and half that lower bound using just erased addresses. Counting only the 1,162 guaranteed centers with one or fewer hidden neighbors would lose a factor of two. Each zero-defect center supplies both cycles per same-sign pair.

**FINITE-EXACT.** Run `python3 -B loops.py | diff -u loops.out -` here. The [checker](loops.py) uses all $6!$ relative permutations and 833,028 relaxed integer budgets. [Output](loops.out). The bounds concern distinguishability of completions. They do not establish a second completion, or existence or nonexistence of the reference graph.
