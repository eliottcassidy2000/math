# A full reserve distribution from dyadic parity blocks

[Shannon's exact worst-input theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/2b2e0ac88d191b32c1ecf77a65958ff4d9e503bc/research/gilbreath-pascal-reserve-exact-dyadic-covering-radius.md) finds the top of the cap-one binary reserve distribution. On a family of horizons with dyadic codimension after folding, the *whole law* splits into independent parity-pricing blocks. There is also a deterministic formula for every marked target in this family. No distributional claim about actual prime tails is used.

Use Shannon's high-bit folds to reduce to width N' and first k' Pascal columns, with 0<k'<N'/2. Put Q equal to the least power of two at least k', and h=N'/Q. Assume r=Q−k' is a positive power of two; the r=0 case simply uses independent majority reads. On each of the Q address classes i mod Q let w_i be the number of ones in the folded target, s_i=h−2w_i and c_i=min(w_i,h−w_i). Partition the Q address classes into r blocks by i mod r, each of size g=Q/r.

**Exact marked distance:** pay Σ_i c_i, then within each block whose strict majority bits have odd parity pay min_i|s_i|. A tie in a block makes its parity correction free.

## Why the constraints are precisely these r parities

By Lucas, the bank repeats its width-Q Pascal columns on each address class. The width-Q matrix P with P_(i,j)=binom(i,j) mod two is its own inverse. Membership in its first Q−r columns means the last r coordinates of P times the word vanish. The indices of these rows have all high address bits equal to one, and all low log₂ r bits ranging freely. A row's dot product is therefore the sum of the block parities whose low indices are subsets of that row index. The low-bit matrix is itself unitriangular Pascal, so the equivalent checks are exactly even parity in each named block, with no hidden constraint coupling two blocks.

Unconstrained majority costs c_i. Reversing it costs another |s_i|, and in an odd block any correcting collection has to reverse at least one class. The cheapest class is sufficient. This proves the formula, including ties. It is one coherent check of the blocks, not a universal rewrite of the integer absolute-difference dynamics.

## Exact fair law

Folding a uniform fair target gives a uniform fair target at width N'. The w_i are then independent Bin(h,1/2). For a single class set B=min(w,h−w), A=|h−2w|, and write

    U(z)=E[z^B],    H_j(z)=E[z^B 1_(A≥j)]  (j≥1).

Conditional on nonzero margins, the majority bits are independent fair bits even after the margins are known. The probability generating polynomial for one block is

    G(z) = U(z)^g + (1/2) Σ_(j=1)^h (z^j−1)
                           [H_j(z)^g−H_(j+1)(z)^g].

Indeed the bracket is the baseline generating polynomial for margin minimum exactly j; half those blocks have odd parity. Any zero margin needs no extra charge. The full reserve law has generating polynomial G(z)^r, since the blocks use disjoint independent sites. Each coefficient multiplied by 2^N is its exact count on the original width, including Shannon's fold multiplicity. The r=0 polynomial is U(z)^Q.

For example at N'=8,k'=3 (h=2,g=4,r=1), the counts at distances 0 through 4 are 8,64,104,64,16. At h=2 generally,

    G(z)=((1+z)/2)^g + 2^(−g−1)(z²−1).

Equivalently the mean is Q E[B]+(r/2)Σ_(j≥1) Pr(A≥j)^g. For fixed Q,r and h→∞, the saving from N'/2 divided by sqrt(h) converges to a sum of independent block variables: on a block the variable is half the sum of g independent |standard normal| margins, minus their minimum times an independent fair Bernoulli. This follows from the binomial CLT and the independence of signs and nonzero magnitudes. Ties have vanishing probability in that limit.

## Three archive comparisons

- [Pascal clock frustration](https://github.com/eliottcassidy2000/math/blob/8ba8f4178e9c126fa9d2eb82d22a4cdd6cc71704/research/gilbreath-robust-pascal-clock-frustration-and-walsh.md): a shared inconsistency can cost more than disjoint witness packing. The dyadic codimension here is exactly what forbids shared penalties across blocks.
- [Gaussian and Gumbel scales for a single Pascal edit](https://github.com/eliottcassidy2000/math/blob/8ba8f4178e9c126fa9d2eb82d22a4cdd6cc71704/research/gilbreath-fair-pascal-one-edit-gaussian-gumbel.md): both are fair-bit distributions, but here minimizing a parity correction yields a minimum of half-normal margins rather than an extreme over ranked Walsh rows.
- [The Rule 30/Collatz rank test](https://github.com/eliottcassidy2000/math/blob/8ba8f4178e9c126fa9d2eb82d22a4cdd6cc71704/research/rule30-rank-mergers.md) distinguishes effective rank from the physical read. Here actual low address bits, not rank alone, certify that the parity costs split.

This is an exact binary reserve distribution and a marked optimization rule on the stated horizons. It does not prove that prime-generated targets follow the fair law or satisfy any gap cap.
