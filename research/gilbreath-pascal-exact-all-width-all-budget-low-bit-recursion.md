# The exact Pascal support frontier at every width and budget

The [even-width low-bit recursion](https://github.com/eliottcassidy2000/math/blob/e732a1a11ff324c2fba59d9c67ab8d67643cd397/research/gilbreath-pascal-exact-low-bit-recursion-dyadic-holes.md) extends to odd widths once the single unmatched even site is charged separately. This computes the entire marked support frontier, with witnesses, over every field. It contains the [right-edge first-drop calculations](https://github.com/eliottcassidy2000/math/blob/d14a645ffc1f8d7fa4df729350bcbff9626b209d/research/ramanujan-gilbreath-pascal-sharp-right-edge-first-drop.md) as slices, but is not a prime-gap result.

## Recursion

Let F(n,k) be the minimum number of nonzero values on the first n Boolean addresses of a multilinear polynomial with constant coefficient 1, all coefficients outside those addresses set to zero and at most k nonzero coefficients. Write d=floor(k/2), with F(n,0)=∞, F(1,k)=1 for k≥1, and F(n,1)=n. Also F(n,k)=1 if k≥n by taking the signed Möbius inverse of the apex delta. For n≥2 and 2≤k<n:

    F(2m,k) = min(2F(m,k), F(m,d)).
    U = F(m,k)+F(m+1,k).
    F(2m+1,2d+1) = min(U, F(m,d)).
    F(2m+1,2d)   = min(U, F(m+1,d), F(m,d−1)).

All arguments shrink with n. At width 125, budgets 8 through 15 ask for 16,16,16,16,16,15,15,13 outputs. At width 97 they ask for 13,12,12,12,9,8,8,8.

## Proof

Split the lowest variable x, writing A+xB. The two output rails are A (even addresses) and A+B (odd addresses), with arguments reindexed as binary masks without the low bit. Counts of coefficients of A and B add. Both coarser prefixes have length m in even width; in odd width A is defined through address m and the second rail ends just before m.

**If B has constant zero**, both rails are marked. Their sum of weights is at least the sum of their independent minima at the full budget k. Taking B=0 attains this sum, also when sizes differ. Indeed F(m+1,k) is either F(m,k) or F(m,k)+1: restrict the larger-width polynomial for the lower bound, and extend the smaller-width polynomial by zero coefficient at m for the upper bound (only its output at m is new). In the equality case an optimizer at m+1 also optimizes at m; in the increment case the zero-coefficient extension from m optimizes at both.

**If B has nonzero constant**, rescale B alone when using a marked support bound for it. On the common m-site prefix, the union of the supports of A and A+B contains the support of B. Thus the total output cost is at least F(m,w(B)), where w means coefficient support. It is separately at least the full even-rail cost F(ceil(n/2),w(A)).
- At even width, whichever of A,B uses at most d terms supplies F(m,d) as a lower bound. Equality uses a minimal A and B=−A.
- At odd width and even budget 2d, if w(B)≥d then w(A)≤d and the unpaired site contributes to the lower bound F(m+1,d). Otherwise the difference-rail bound is F(m,d−1). The first term is attained by a minimizing A at m+1 and B the negative of its restriction to the first m coefficients, so the odd rail vanishes. For the second, take a minimizer P at (m,d−1), use B=−P and extend A=P by its unique coefficient at address m that forces A(m)=0. The coefficient of the top term enters A(m) with multiplier one. This uses at most 2(d−1)+1 terms and has cost F(m,d−1).
- At odd width and odd budget 2d+1, one of the two rails in the lower bound comes from at most d terms. Monotonicity in width bounds the cost below by F(m,d). Use the same top-coefficient repair with P minimizing at (m,d), now allowed by budget 2d+1.

This also constructs optimal coefficients recursively. The new operation is not an output erasure free of charge: the unmatched even output can be canceled, at the cost of at most one additional coefficient. It matters whether that coefficient fits the integer budget.

## Replay

Memoize the recurrences. At any recursion depth the width is floor or ceil of n divided by the corresponding power of two. After j budget halvings, the budget differs from floor(k/2^j) by at most two, because the only extra move decreases a halved budget by one. Thus the scalar calculation visits O((1+log n)(1+log k)) states. Constructing an explicit full vector naturally takes more work.

For independent binary replay, for every n≤22 enumerate odd masks u<2^n. Set v=u, then for each bit b and each i<n containing b XOR v[i xor b] into v[i]. Minimize popcount(v) over popcount(u)≤k. All 253 width–budget pairs matched. This enumeration does not enter the proof, which uses only zeros, additions, and scalar multiplication.

The [one-time erasure atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-half-lattice-pascal-erasures.md) suggested keeping both physical rails before comparing them; the [curried boundary card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) keeps the terminal address rather than an unmarked bulk statistic. Three older draws: [March recursive staircase coding](https://github.com/eliottcassidy2000/math/commit/b2ad9bf7acc1752346c60dd207a7406ff137d0ed) separates marked interleaved subproblems; [July unit-residue witness](https://github.com/eliottcassidy2000/math/commit/8ba4b951e81ddebf0569e4aa8314c4673943af52) distinguishes an existence obstruction from an explicit repair; [December odd-width last-step collisions](https://github.com/eliottcassidy2000/math/commit/8b4b8292cb9ae64aa1cc2e6b71126d78a7a9ace0) exemplify why the unmatched final test needs its own rule. These are not transfers of a prime-height estimate. The unresolved step is constraining the actual prime-gap lifts and their absolute comparisons.
