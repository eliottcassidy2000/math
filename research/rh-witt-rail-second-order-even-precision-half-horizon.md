# The Witt rail footprint has a half-horizon penalty at even precision

In the [independent tap architecture](https://github.com/eliottcassidy2000/math/blob/276c1f1b7cc346bc22532cf58ba99aeac6c10a2e/research/rh-witt-rail-count-closed-form-and-direct-coloring.md), taps i,j conflict if i+j≤D and their truncated p-adic valuations add to more than k. Charge each rail its largest tap degree. This refines [the leading-order footprint](https://github.com/eliottcassidy2000/math/blob/748bece5ed2846b90341fb9da1e3388b85b34192/research/rh-witt-independent-rail-length-sharp-leading-budget.md), not an estimate on RH.

Set M=p^(floor(k/2)+1), q=floor((D+M)/(2M))≥2, T=D−qM, P=p floor(D/p), and B=P+M q(q−1)/2. The optimum W satisfies

    k odd:     B ≤ W < B+3M;
    k even:    B+T−2M < W ≤ B+T.

In particular relative to the same exact rounded baseline, odd precision has only O(M) extra cost while even precision has an extra D/2+O(M). The upper constructions also minimize the number of rails.

The first q high taps form a clique. Combining that clique with the rail of P yields the lower bound B (at most the largest clique bill can be replaced by P). Give taps iM for i<q singleton rails, and the rest of the high taps one large rail. Every low tap above T can join that rail because of the degree cutoff.

For odd k=2a−1, choose the largest I<q coprime to p; it is at least q−2. Its singleton has valuation a, so the residue test permits all low taps to share it. Add the remaining ones at most T there. The extra cost is bounded by max(0,T−IM)<3M. For even k=2a, the low taps at most T can use one extra rail of cost at most T. Let ell be the largest tap of exact valuation a at most T. It is adjacent to all q initial high taps, so the augmented clique and the last rail require at least B+min(qM,ell). Because T−ell<2p^a≤M and T−qM<M, the stated lower bound follows.

This prices a marked clique, a named low tap, and the last physical return separately. Compare the [Sudoku composition ledger](https://github.com/eliottcassidy2000/math/blob/428fc2efe758c064de5d80fe29445a0d55d84707/research/sudoku-tiling-six-bit-dictionary-and-20-to-32-composition.md), the [Beal determinant minimum](https://github.com/eliottcassidy2000/math/blob/1660e9655a0909e571841f16e0b23f2367b1e92f/research/beal-preprint-equation-number-ledger-and-six-flag-minimum.md), and the [square-sum ladder separation](https://github.com/eliottcassidy2000/math/blob/b07f5ab23369796ae7a2296de2d665d165e277db/research/seven-twenty-one-sixty-three-ladder-square-sum-quadratic-fence.md): in each, merging reports does not remove the cost of named constraints.
