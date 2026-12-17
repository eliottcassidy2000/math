# An exact inverse-Pascal reserve for future Gilbreath appends

**Proved finite certificate.** The [two alternating aftershock reads](https://github.com/eliottcassidy2000/abstract-structures/blob/be38cbd7cb63467c76f1d26483773b6daf8592c8/research/gilbreath-two-tail-reads-sharp-aftershock-budget.md) optimized over individual unknown drivers. The [old inverse-Pascal block certificate](https://github.com/eliottcassidy2000/math/blob/b3c0c86fda36deb1d574fafc4e3c4f1091afd2cd/research/gilbreath_binary_tail_block_certificate_inverse_pascal_20261214.md) paid for an unknown future parity row by a stencil weight. Instead, solve its marked inverse exactly and minimize the number of ones over all its possible boundary seeds. This gives a sharper certificate without assuming anything about actual future residues.

## Exact prefix minimum

Use the aligned even half-gap rows b_k(t) of the block certificate, with right endpoint T fixed. The original marked suffix b_0 is binary. At step k suppose b_k is already certified binary on [A,T]. Parity satisfies b_0(t)=Δ^k b_k(t) mod 2 wherever its stencil fits, with Δ the backward XOR difference. On [A,B], if B≥A+k−1, the first k bits of a trial row z are a free seed. For t≥A+k solve

    z(t) = b_0(t) XOR { z(t-j) over all nonzero submasks j of k }.

Each of the 2^k seeds yields exactly one trial row and these exhaust all sequences obeying the contained equations. The true b_k on this interval is one of them. Let m_k(A,B) be their minimum Hamming weight; if fewer than k entries are present, all are unconstrained. The minimum is exact for these equations, not necessarily for realizable nonlinear continuations. It is nondecreasing in B, since every extended trial restricts to a shorter trial.

If all old half-drivers and the pending input half-gaps are ≤H, H≥2, take the first B where m_k(A,B)≥H−1. Against those H−1 binary ones the next incoming carry drops to at most one. Thereafter it stays binary, so the next aligned row is certified on [B,T]. Repeat with A←B. The last old odd wall value 1 folds with an even value 0 or 2 and stays 1. A failure to find B reports no certificate, not a failed wall.

This greedy inverse test is never worse than the local count-only stencil test on the same input and cutoff. If b_0 has (H−1)·2^popcount(k) ones on [A+k,B], then every inverse word has ≥H−1 ones on [A,B]; each inverse bit can supply at most that stencil weight to the original row. By induction the greedy inverse cut never trails the greedy count-only cut, because enlarging the read interval cannot lower the minimum: all trial words restrict to trials on the smaller interval. The improvement can be arbitrarily large. At k=1, put just one old 1 at location j inside a length-L strip. Its two preimages are complementary step functions and m_1=min(j,L−j), using zero-based positions j≥1. The one mark at the midpoint forces about half the strip, while the same mark near the edge forces only one.

## Cheap dyadic stages; general Walsh stage

If k=2^h, then Δ^k=1+shift^k. The coordinates fall into k independent lanes indexed modulo k. In each lane take successive XOR prefix sums of the given old bits, starting from zero at the lane's first coordinate. If those trial bits have w ones in a lane of length l, choosing its other seed replaces w by l−w. Therefore m_k is the sum of min(w,l−w) across lanes, computable by one pass.

For general k each z(t) is an affine form α_t·x+c_t of the k seed bits x. Accumulate signed counts D(a)=Σ_{t:α_t=a}(−1)^c_t. On a prefix of length L the exact minimum is (L−max_x Walsh(D)(x))/2. A single minimum takes O(k2^k) Walsh operations plus the initial form pass. The simpler seed replay used below short-circuits a seed after its running weight reaches H−1. Neither algorithm returns the next actual integer edge.

## Prime-derived replay

Start with half-gap 1 at prime 5 and roll the even right edge by prepending the next half-gap and folding through every old half-entry. The odd wall separately updates as abs(old wall−2·new last even half-entry). At prime 38,873 the wall is 1; the longest binary suffix starts at depth 3 (zero-based) and has length 4,091. The largest old half-driver is 3. For a hypothetical cap H=128, the following are the successive certified cuts, relative to the start of that tail:

    inverse:
      240 503 775 1043 1318 1587 1872 2163 2458 2744 3045 3347 3638
    greedy count-only stencil:
      240 743 1262 2267 2785 3809 then no certificate

Thus the exact inverse pass certifies at least 13 appends versus six for this local count-only rule at full-gap cap 256. The next 13 actual prime gaps through 39,023 had maximum 26, so the certificate covers that genuine block. This is not a bound on arbitrarily late prime gaps. The exact seed minimum was independently checked against exhaustive application of Δ^k to every output word of length ≤8, for k≤min(5,L) and all reserve targets 1 through L (21,372 cases).

Replay pseudocode: for each stage k and candidate B, enumerate every binary seed of length min(k,B−A+1), append forced bits by the displayed submask rule, and compute its weight; locate the first B where all weights reach H−1. For the baseline, scan old bits from A+k until (H−1)·2^popcount(k) ones. Start both scans at offset A=0 in the marked suffix. Stage k certifies append k+1, not append k.

The [marked Pascal quadratic pulse atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md) gives the analogous exact Walsh observer when an address restriction is quadratic; here Walsh optimizes affine initial conditions. The [thin-tail Pascal decoder](https://github.com/eliottcassidy2000/math/blob/b3c0c86fda36deb1d574fafc4e3c4f1091afd2cd/05-knowledge/results/kaczynski_gilbreath_right_edge_sparse_pascal_obstruction_20261212.md) retains a periodic kernel; our power-of-two horizon has a literal periodic kernel of free lane complements. The [ordered fold obstruction](https://github.com/eliottcassidy2000/math/blob/da1df2bbd0b42eb98006a4c84bb2d8557e6f38ca/research/gilbreath-reset-multiset-obstruction-versus-ordered-fold.md) explains why moving one mark with the count fixed changes the admissible reserve. None of these replaces the missing uniform arithmetic control of primes.
