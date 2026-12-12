# A planar distance certificate for the decimal 6/7 tail question

Question: does some digit other than 6 or 7 occur infinitely often in π? Equivalently, is there no N after which every decimal digit is 6 or 7? This note gives a sharp geometric consequence of the negation, and a control showing why irrationality measures do not prove the desired statement.

We reuse two distinct archive mechanisms: [retaining the radix and exact digits](https://github.com/eliottcassidy2000/math/blob/19d7ce819733dbf4025359ac3f6ba07a45d78098/05-knowledge/results/golden_digit_carry_20261003.md), and [certifying a finite palette for a planar distance graph](https://github.com/eliottcassidy2000/math/blob/19d7ce819733dbf4025359ac3f6ba07a45d78098/05-knowledge/results/merge_18_19_11_22_collatz_hn_20261018.md). Here the two-bit color is literally a digit, not a field-residue image or a golden-base carry.

## Exact multi-band chromatic number

Let C consist of the real numbers whose fractional decimal digits are all 6 or 7, in [0,1]. Equivalently C=2/3 + { Σ_(j≥1) b_j 10^(−j) : b_j∈{0,1}}. For different points in C² let j be the first place where their pair of digits differs, and h∈{1,2} the Hamming distance of the two binary digit pairs at that place. Their Euclidean distance lies in the corresponding closed interval

    I_(j,1) = 10^(−j) [8/9, √101/9],
    I_(j,2) = 10^(−j) [8√2/9, 10√2/9].

In a changed coordinate the leading difference is ±10^(−j), and the later tail changes it by at most 10^(−j)/9. An unchanged coordinate contributes at most 10^(−j)/9. This proves the bounds. These intervals are pairwise disjoint over all (j,h): √101<8√2, and the upper endpoint at the next level is smaller than the lower endpoint at the current level. Consequently for points of C², membership in a band is *equivalent* to its (j,h) tag even though not every distance in a band need occur.

Pick a finite list of bands and join points of C² exactly when their distance belongs to the union. The exact chromatic number is 2^b where b is the number of bands in the list (duplicates discarded). At a level with only h=1 selected, read the parity of its digit pair. If only h=2 is selected, read the first bit. If both are selected, read the pair. Concatenate these colors across the chosen levels. Adjacent points are separated at their first differing level. For the matching clique fix all unselected levels to 00, and at each selected level independently choose one of {00,10} (h=1 only), {00,11} (h=2 only), or all four (both). The first difference between any two choices is therefore a listed band. In particular *every* fixed-distance subgraph on C² is bipartite, and a band can support a robust two-color certificate even if exact distances are not resolved.

For T_N={ frac(10^n π): n≥N }, an eventual 6/7 tail would put T_N×T_N inside C² for some N. Thus to refute it one may produce triangles with all three distances in a common band in T_N×T_N for arbitrarily large N, or more generally finite band graphs violating the stated palette at arbitrarily late indices. These are sufficient tests, not necessary tests. Their advantage over exact unit-distance requests is that they can be verified from finite rational interval enclosures; the need for witnesses arbitrarily late remains unproved.

## What would not settle it

Write t_j for binary Thue–Morse digits. The number 2/3+Σ_(j≥1) t_j 10^(−j) has the restricted alphabet, is transcendental, and has irrationality exponent exactly 2, using [Bugeaud’s Thue–Morse–Mahler theorem](https://www.numdam.org/articles/10.5802/aif.2666/) and invariance under nonzero rational scaling and rational translation. Even exponent 2 for π, if proved, would not by itself exclude this alphabet. Nor does testing an arbitrarily long *finite* prefix settle the eventual-tail statement. The decimal question and Hadwiger–Nelson for the full plane are both untouched by the band theorem.
