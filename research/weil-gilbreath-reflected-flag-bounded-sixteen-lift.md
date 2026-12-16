# The reflected Gilbreath flag has a bounded height-16 lift at every depth

The right parity lineage has [unbounded height](https://github.com/eliottcassidy2000/math/blob/66a1453cdb3ea21269eba9af847fa4062c70325f/research/ramanujan_gilbreath_right_flag_even_padding_linear_height.md). The **left** lineage behaves differently: there is a nested flag-free reverse history for every depth, with values in [0,16] and terminal row (0,0,1,0,2). The terminal central comparison is the only odd downward drop. This complements the [finite reflected cap-13 exclusion](https://github.com/eliottcassidy2000/math/blob/30765586ef510f103db7f068d2d5f9883e25c294/research/gilbreath-isolated-flag-even-padding-linear-growth.md); this construction does not determine the least cap.

## An explicit infinite recipe

Write each row from its **original left edge**. At reverse depth t, the first three values cycle in order:

    t mod 4     first three
       0         0,0,1
       1         1,1,1
       2         1,2,3
       3         0,1,3

Append columns C_0(t),…,C_(t+1)(t). The first five columns are given by a finite prefix and then an absolute-phase table (indexed by t mod 4, not by time since the prefix):

    column    prefix starting at t=0      phase table
      0            0                      4,2,4,6
      1            2,2                    10,6,6,10
      2            0,4,4                  0,16,0,16
      3            0,4,8,12               16,16,16,16
      4            0,4,4,4,4              0,0,0,0

For all j≥4, define C_(j+1)(t)=C_j(t) XOR C_j(t−1) with C_j(−1)=0. These columns only contain 0 and 4.

## Verification

Write D(y)_i=|y_(i+1)−y_i|. The first three comparisons at time t+1 give the listed first three values at time t, since column zero at times 1–4 is respectively 2,4,6,4, repeated. Each of these comparisons is either an ascent or has an even difference if descending (in this suffix check the first two comparisons are nondescending except even ties are harmless). For the padding, the required identity is

    |C_(j+1)(t+1)−C_j(t+1)| = C_j(t)  (j≥0,t≥0).

For j<4 it is a finite substitution: check t=0,…,8 and thereafter both sides are 4-periodic. For j≥4 it is the binary XOR cancellation on the two symbols 0,4, for which absolute difference equals XOR. Padding differences are even automatically. Thus D(row(t+1))=row(t), with no odd downward drop in any row of positive reverse depth. At t=0 the two even-padding entries are 0,2 from the prefixes. The sole odd downward drop of (0,0,1,0,2) is 1 to 0, exactly the central marked edge. The parity of the first three entries is the reflected right-hand three-bit cycle, and all later entries are even. This gives the claimed verified lineage at every depth, not just arbitrarily large independent finite examples.

First rows for replay:

    0 0 1 0 2
    1 1 1 2 2 4
    1 2 3 4 6 4 8
    0 1 3 6 10 16 12 4
    0 0 1 4 10 0 16 4 0

The exact test was also replayed through reverse depth 350. The mechanism is a period-four boundary strip patched by a finite transient and completed with a scaled Rule 90 tail. This is why a three-cell free-boundary cycle alone is insufficient but boundedness is still possible. An infinite backward crop is not an infinite forward trajectory from one prime-gap tape, does not realize a larger uncropped flag configuration automatically, and does not dispute any cap below 16.
