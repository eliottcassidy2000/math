# The antipodal domino test is ordinary matching parity plus one size bit

Start from [Shannon's antipodal band model](https://github.com/eliottcassidy2000/math/commit/aaec9501f8a5b53831a5d30a5ba91afdcd52a12e). In shifted coordinates the legal selected sites avoid distance 2j+1, and the interlacement matrix is I+A+J over F₂, where A is the induced graph of odd distances 1,3,…,2j−1. There is no need to guess a global kernel bit or determinize a kernel automaton. A legal mask succeeds precisely when

    its size is even, and each connected component of A has odd total matching count,

where the empty matching is counted. This holds in every usable order and at all budgets.

## Why the rank-one correction separates

Put Q=I+A. If Q has a kernel vector u, then 0=u^T Q u=Σu_i because Q is symmetric with diagonal ones. Thus J kills that vector too, and I+A+J is singular. If Q is invertible, the determinant lemma tests 1+1^T Q^(−1)1. Write w=Q^(−1)1. The linear character x↦x^T Q x is x↦x^T Q w. In an orthogonal decomposition of the nonsingular symmetric form, split off norm-one lines one by one until the remainder is alternating. The latter has even dimension and its character vector is zero. Each norm-one line contributes one to w^T Q w, so 1^T w≡dim Q modulo two. This proves the even-size condition. Finally in det Q all permutation cycles of length at least three cancel in pairs by reversing the first such cycle. Fixed points and transpositions contribute exactly all matchings of A, with weight one. The parity test factors across its components.

In particular the all-crossing case has no edges in A so only the size bit remains. For j=1 a run of n consecutive selected vertices has F_(n+1) matchings, odd unless n≡2 mod 3. The legality constraint permits at most three consecutive occupied sites, recovering the 1/3 run rule and its parity consequence directly.

## A deterministic circular transfer

Let d=2j−1 for j≥1 and assume q>2d and large enough for the cyclic legality scan; shorter usable cases can be checked directly. Use 2^d pending masks. The bit at offset t records whether the future vertex at t is already promised to an earlier endpoint. Shift the window by one after every site.
- At an unoccupied site, a pending current promise is illegal; otherwise only shift.
- At an occupied promised site, consume the promise and shift.
- At an occupied free site, either leave it unmatched or promise it to a future unreserved vertex at distance 1,3,…,d, then shift.

Each step is a 2^d×2^d binary matrix indexed by pending masks. The trace of the word's product over F₂ equals the parity of all matchings, including those crossing the seam: reading each forward short edge fixes its unique circular reservation state, and every closing state trajectory reads one matching. Track the product itself, the usual distance-2j+1 legality register, and the selected-site parity. This gives a deterministic finite-state count at fixed j and any budget without searching for kernel witnesses.

At j=2 each matching transition is just 8×8. A literal physical rotation-and-swap replay agrees with the circular transfer (including every budget) through q=23 in all tested usable lengths above 10. The all-budget counts are:

    q:        11    13    17    19    21     23     27      29      31
    count:   56   170  1174  3022  6679  15848  94195  236583  594860

At q=23, budgets 0,2,4,6,8,10 have respective counts 1,184,2737,8464,4209,253. In particular the six-domino value is 8464 rather than the 6670 at j=1. These are labeled counts in the one-flexible-layer model, not the unrestricted Lovász problem.
