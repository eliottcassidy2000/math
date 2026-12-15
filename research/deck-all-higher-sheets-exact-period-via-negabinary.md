# Every sheet count at least seven has no exceptional early universal scales

For the abstract s-sheet deck model with integral capacities and target in the positive-stock column lattice, let L_s be the least common multiple of the Smith exponents of affine bases on the (s−2)-bit cube, equivalently of nonsingular binary matrices of order s−2 after normalizing one vertex to zero. **For every s≥7, the universal scales are precisely all positive multiples of L_s.** This settles the presence or absence of finite early holes in the *universal* law; it does not purport to tabulate the rapidly growing integers L_s or remove the finite holes of individual stocks.

[Ramanujan's quadratic cutoff](https://github.com/eliottcassidy2000/math/blob/fcd6a5779b424589d6792f234d79002a9fcc0719/research/ramanujan_deck_eight_sheet_exact_2520_and_uniform_quadratic_cutoff.md) says L_s divides every universal multiplier, and every multiple h≥Δ_s(Δ_s−1) works, where Δ_s is the maximal affine basis determinant of the (s−1)-bit cube. It suffices that L_s exceeds this cutoff. Hadamard gives Δ_s²≤B_s=s^s/4^(s−1). The [seven-sheet law](https://github.com/eliottcassidy2000/math/blob/11bc52055d5465ca8d0241d34d396eff346d1352/research/deck-seven-sheet-sharp-universal-sixty.md) and [eight-sheet law](https://github.com/eliottcassidy2000/math/blob/dde374f8964f7d80811b61ffcd879a8ff74cf3d1/research/deck-eight-sheet-sharp-universal-2520.md) already handle s=7,8. For s=9,10,11, embed the known order-six Smith witnesses for 2520 and the following two order-seven binary matrices, listed by little-endian row masks:
```
3,50,102,85,53,105,26     |det| = 11
114,109,11,7,110,60,92    |det| = 13
```
The prime determinants are the Smith exponents. Identity padding preserves the exponents, so L_s is divisible by 2520·11·13=360360 in those three dimensions. This exceeds B_s in all three, by direct substitution.

## Negabinary supplies all small Smith exponents on a logarithmic number of rows

Put k=floor((s−2)/2). Build a binary lower unit-triangular matrix T with k successive levels: two sites on each nonterminal level and one on the last. Below the diagonal, enter 1 exactly for every connection from the preceding level to the next, and zero otherwise. Let e be 1 on the first level only. Solving T x=e gives the value (−2)^j at every site of level j. For a binary selection row z choosing at most one site at each level, the bordering matrix
```
[T e]
[z 0]
```
has order 2k and determinant −z T^(−1)e, i.e. minus the signed base-(−2) value of the chosen digits. Integral elimination of the unimodular T block leaves that single value, so a nonzero magnitude m is not merely a determinant, but the largest Smith factor. Unused coordinates can be identity-padded.

The length-k digit sums are a whole integer interval: at the next step the translated copy is shifted by ±2^k and touches the first interval without a gap, since the first contains exactly 2^k integers. Thus all absolute magnitudes up to M_k occur, where M_k=(2^(k+1)−1)/3 for odd k and (2^(k+1)−2)/3 for even k. In particular L_s is divisible by lcm(1,…,M_k).

For s=12,13, M_k=21 and lcm(1,…,21)=232792560 is larger than B_s. For s=14,15, M_k=42 and already 2^(M_k−1)/M_k > B_s. This last estimate works thereafter: each binomial coefficient in row M−1 divides lcm(1,…,M) (for each prime, Legendre's formula counts at most floor(log_p M) carries). Their largest is at least 2^(M−1)/M. When s increases by two, M changes to 2M or 2M+1, so this bound grows by at least 2^M/3. In contrast B_(s+2)/B_s = (s+2)^2(1+2/s)^s/16 < (s+2)^2/2. For s≥14, M≥s and 2^s/3 > (s+2)^2/2, and these inequalities persist under the step. This proves domination in every remaining dimension.

The minus sign is essential for keeping the tableau binary: the matrix has no negative entries, the alternating sign emerges when it is inverted. Compare the [alternating Farey return](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/farey-exit-skewness-identifies-parent-split.md), [the one-hub matrix mechanism](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/one-hub-open-matrix-transfer.md) for retaining the single bordered coordinate, and [conic Smith control](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/conic-smith-control-dual-planar-rigidity.md) for why the invariant factor, not just the determinant, is the right output. The theorem concerns the abstract positive stock model, not the existence of geometric shtuka charts.
