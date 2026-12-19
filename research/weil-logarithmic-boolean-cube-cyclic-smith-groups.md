# Boolean cubes realize prescribed cyclic Smith groups in logarithmic dimension

The [all-but-one construction](https://github.com/eliottcassidy2000/math/blob/117a6a11a068ea741613a7271616499ece683770/research/euler-boolean-cube-prescribed-odd-smith-groups.md) presents Z/s using s+1 cube coordinates. A binary recurrence gives a different construction using **at most 3 floor(log₂ s)+2 coordinates** for every s≥2, with exactly one nonunit invariant factor, namely s. Thus the dimension needed grows only linearly in the number of digits, not in the order of the cyclic group. No primality condition is required.

## A 0–1 presentation

Use generators x, y, r and relations x+y=0, r+y=0, so y=−x and r=x. Treat the first binary digit of s as a current pair (U,V)=(x,y), with values (x,−x). For each subsequent bit b, introduce a fresh C and a fresh V', with relations

    C+V=0,
    U+C+(b times r)+V'=0.

This gives C=U and V'=−(2U+bx). Except on the last bit, introduce a fresh U' and the relation U'+V'=0. Continue with (U',V'). On the last bit, replace that step by the single relation V'=0. Every relation is a list of distinct generators with coefficient 1: in particular the reserved copy r is neither the initial U=x nor a later U'. The two start relations and all later definitions eliminate generators with unit pivots until only x remains. The final relation is exactly s x=0, so there is no additional torsion or free rank.

For L=floor(log₂ s) there are 3 initial generators, 3 for each of the first L−1 trailing bits and 2 for the last. The same number of relations gives a square Boolean matrix. Its rows are nonzero and distinct by inspection of the fresh generator defining each row; the final singleton is also distinct. To realize it as a cube bank, keep the origin together with one vertex for each relation row and augment by a leading 1. Subtracting the origin row splits off a unit, leaving exactly the presentation just proved. For a direct sum of cyclic orders s_i, put the blocks on disjoint coordinates and share one origin. One can choose the smaller of this bound and s_i+1 for each block.

For example a cyclic 3¹⁰ defect can be realized in at most 47 coordinates (rather than 59,050); elimination recovers the full order, not merely the loss of rank modulo 3. This is an upper bound on the cube dimension, not a proof of optimality. It is an ordinary finite integer presentation, not a global descent construction.
