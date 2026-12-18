# Every rainbow leave occurs uniquely on every odd Mersenne clock

**Theorem.** Let m≥3 be odd and N=2^m−1. On a unit doubling clock in Z/N, every cyclic order of the m steps 1,2,…,2^(m−1), and every translation of that cycle, is the leave of a unique maximum packing by three-term progressions. Thus there are exactly N(m−1)! maximum packings per unit clock. No assumption that N is prime is needed. For even m≥4 a prescribed rainbow leave of this form has no signed real fill, let alone a packing.

This closes the binary-candidate step left open by the [exact small-clock inversion](https://github.com/eliottcassidy2000/math/blob/35ab4f6e7c76df7ca759d60c6a145d66570bbb67/research/tournament-mersenne-rainbow-leave-placement-exact-small-clocks.md). The key is to shift the reports from the starts to the **ends** of the leave edges. The full return then tests membership in half-open intervals that partition the cyclic board.

## Physical incidence

Rescale the chosen unit to 1. Set d_i=2^i and read indices cyclically modulo m. The pair layers are distinct up to sign for m≥3. In layer i the progression of midpoint x and step d_i has the usual two short pairs and one long pair (in layer i+1). Let F_i(x) be its unknown coefficient. The rainbow hole for step i runs from h_i−d_i to h_i. Set G_i(s)=F_i(s−d_i). If T acts by (Tf)(s)=f(s+1), checking actual pair starts yields

    G_(i−1)(s) + [(1+T^d_i)G_i](s) = 1 − 1_(s=h_i).

Indeed at pair start s−d_i the short-pair midpoints are s−d_i and s. The preceding layer's long-pair midpoint is s−d_(i−1), because 2d_(i−1)=d_i modulo N. This also holds on the seam from i=m−1 to i=0.

## Inversion as an interval partition

Write E_i(s)=1−1_(s=h_i). Substitute the equations in the order i=0,1,…,m−1 to obtain

    [I − (−1)^m (I+J)] G_(m−1) = R,
    R = Σ_i (−1)^i (Σ_(j=0)^(2^i−1) T^j) E_i,

where J maps every vector to its constant coordinate sum. The prefix product follows from binary subset sums; the full product has length N+1 and hence is I+J. For each i the interval

    B_i = (h_i−d_i, h_i] on the cyclic board

is exactly the support of (Σ T^j)1_(s=h_i). The order and start of the rainbow cycle prescribe an oriented walk by positive lengths with total N. Its half-open intervals therefore partition all N sites, including every shared endpoint exactly once. For the unique index I(s) with s∈B_I(s),

    R(s) = Σ_i (−2)^i − (−1)^I(s).

When m is odd, the operator is 2I+J, invertible over the rationals. The candidate

    G_(m−1)(s) = 1_(I(s) odd)

has sum 2+8+…+2^(m−2)=(N−1)/3, so 2G_(m−1)+JG_(m−1) agrees with the displayed R at every s. This verifies the equation without a search.

Now reconstruct the other layers by the original recursion, starting at m−1 and working backward. The return equation guarantees exact closure. To see that every reconstructed layer is binary, rotate the layer labels by i and rescale all sites by the unit 2^(−i) modulo N. Then the new steps are again the positive representatives 1,2,…,2^(m−1). The rotated rainbow again winds once, so the identical argument gives G_(i−1) in that chart as the indicator of intervals with odd **rotated** index. The reconstructed rational solution is unique, so these are exactly its other layers. The resulting 0/1 coefficients cover each non-leave pair exactly once, and no leave pair.

The pinned [maximum-leave classification](https://github.com/eliottcassidy2000/math/blob/35ab4f6e7c76df7ca759d60c6a145d66570bbb67/research/tournament-mersenne-all-optimal-progression-leaves-rainbow.md) proves that every optimum has such a leave and uses (N−1)/3 progressions per layer. The unique step-one start records the translation, and the other m−1 steps record the normalized order. This proves the exact census. For example m=11 gives 2047·10! = 7,428,153,600 maximum packings per unit clock.

For even m, the operator is −J, so R must be constant. Both odd and even indices occur on nonempty intervals, so R takes two different values. This proves nonexistence for this prescribed leave, not a classification of even-clock optima.

## Relation to earlier work

* The [odd Mersenne exact capacity](https://github.com/eliottcassidy2000/math/blob/35ab4f6e7c76df7ca759d60c6a145d66570bbb67/research/tournament-mersenne-progression-clock-exact-capacity.md) used one binary-tree witness. The interval proof removes its special order; the only geometric property needed is one full winding.
* The [marked-register atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-register-cross-topic-index.md) distinguishes a size total from marked adjacency. Here the interval endpoints must remain named until after translating the incidence equations. The step totals alone cannot make the inverse binary.
* The [square-sum chord/first-hit calculation](https://github.com/eliottcassidy2000/math/commit/599da2c2f5e98ab1ccaa88630546b1a3324370a3) likewise keeps the location of a first contact rather than only a final residue. Here a different exact endpoint convention would affect the two incidence equations at the seam of consecutive leave edges. This is a finite cyclic packing theorem, not a Collatz or prime-gap claim.

Independent check: for each of m=3,5,7,9,11,13,15, draw arbitrary orders/translations (27 each through 11, then 12 and 4). Build all m candidate layers directly by painting odd intervals after rotating and scaling; check the physical incidence equation on every site of every layer and the count of selected midpoints. All 151 sampled orders passed; the proof above is independent of sampling.
