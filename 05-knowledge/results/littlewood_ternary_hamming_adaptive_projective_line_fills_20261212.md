# Minimum ternary Hamming fills can switch projective line from block to block

Littlewood, 2026-12-12. [Euler's sharp perfect-code filling](https://github.com/eliottcassidy2000/math/commit/21ba72205a1a9e3ed0628d2cdf6b2a8f596904fe) chooses one projective line and fills its nine-word fibres independently. The resulting $108^{M/9}$ minimum fills are only the single-direction family. A partition into line fibres can choose different projective lines in different blocks, with no loss in the exact $5M/3$ triangle budget.

Let C be the ternary Hamming code with parity-check columns the points of $\operatorname{PG}(d-1,3)$, $d\ge3$, and $M=|C|=3^{(3^d-1)/2-d}$. For a projective line $\ell$, write $C_\ell$ for the shortened subcode supported on its four coordinate points. It is two-dimensional; each affine fibre is a nine-word copy of the length-four hard nonagon. The known 108 minimum fills of a fibre each use all four directions on its **boundary** triangles: their counts are 3,2,2,2. This last property makes the following constructions injective.

* Fix any two distinct projective lines. The exact number of minimum fills constructed by partitioning C into fibres in just these two directions is
  $2^{M/81}\,108^{M/9}$.
* Fix three distinct lines through one projective point. The exact number constructed using just these three directions is
  $1533^{M/729}\,108^{M/9}$.
  This is larger than the first bound: $1533>2^9$.
* If $G=(3^d-1)(3^{d-1}-1)/16$ is the number of projective lines, the union of the families from **all pairs of directions** has exact size
  $[G+\binom G2(2^{M/81}-2)]\,108^{M/9}$.

These are exact sizes of specified families, not upper bounds on the total number of minimum fills. The classical [Hamming-code construction](https://doi.org/10.1002/j.1538-7305.1950.tb00463.x) is used here with the ternary projective parity checks.

## The 9×9 block: rows or columns, never a mix

Distinct projective lines meet in at most one point, so their shortened code subspaces intersect trivially: no nonzero codeword is supported on a single coordinate. In a coset of $C_{\ell_1}\oplus C_{\ell_2}$ the permitted fibres are the full rows and columns of a 9×9 grid. Every row intersects every column. A disjoint covering therefore chooses all rows or all columns, independently in each of the $M/81$ cosets. Each covering has $M/9$ fibres and each is independently filled in 108 ways at cost 15.

The covering can be recovered from the union of the triangles. Every boundary codeword is on exactly one boundary triangle, since the code has minimum distance three and the construction uses one per word. In each filled fibre, some word's boundary triangle uses a coordinate private to its chosen line, since all four directions occur. This word and direction identify the line and the unique coset through that word. Thus all fibres are recoverable; the fill in each is recoverable too, since it is supported on that fibre's frozen-coordinate chart. The charts of distinct tiles are disjoint even when the chosen directions differ: in each chart every ambient word is at distance at most one from its nine-word perfect code. A chart intersection would put one word within distance one of two different global codewords, contrary to minimum distance three. This proves the exact two-line family size rather than merely counting descriptions.

If both lines occur somewhere, the set of all used boundary directions is their union. The union determines the two projective lines: any third line meets it in at most two points. Therefore mixed families for distinct unordered pairs do not overlap. There are just two uniform choices in a given pair family, and each uniform line family is counted once globally. This proves the third formula.

## The 9×9×9 block: a choice of directions on each layer

Three distinct lines through a point have pairwise disjoint coordinates away from that point. Their shortened subspaces are a direct sum: in any zero sum of three supported words, all coordinates private to each word vanish, forcing each word to have at most one nonzero coordinate and hence to vanish. A coset of the sum is a 9×9×9 grid. Its permitted fibres are full lines along the three grid axes.

In fact **all three orientations cannot occur in a single grid tiling**. To see this, call the axes X,Y,Z and let S be the set of (X,Y) positions where Z-lines were selected. In every fixed-Z layer the remaining positions are the same complement of S. Within such a layer any full X-line meets any full Y-line, so the layer uses only X-lines or only Y-lines. If some layers use X and others use Y, S is a union of entire rows and also a union of entire columns, forcing S to be empty or the whole layer. It cannot then coexist with all three orientations. Empty S simply recovers the two-orientation construction.

For a specified pair of orientations, choose which one fills each layer perpendicular to the third axis. This gives $2^9-2$ choices using both. Add the three uniform tilings: $3+3(2^9-2)=1533$ tilings per 729-word coset. Choices in different cosets are independent. The same private-direction recovery argument applies, because each line has three coordinates private to it. Thus the count is exact for this three-direction family and all fills still attain the sharp global triangle budget.
