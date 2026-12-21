# Conditional raw precision: exact next-bit read bank in the wheel language

Continues the [marked difference lattice](https://github.com/eliottcassidy2000/math/blob/53885a4235cb74e732d5e58f9fb12d5d6ce06669/research/gilbreath-wheel-compatible-marked-difference-lattice.md) and [formal all-prime Smith comparison](https://github.com/eliottcassidy2000/math/blob/e4fd3e2a77303abe28125dc8961c7a6776d14709/research/arithmetic-tensor-local-smith-staircase-all-primes.md). The arithmetic unit charts are now actual allowed wheel paths, not independent higher-bit variables.

Fix the starting position, outer rank endpoints, and original mod-4 tape. At level k>=1, two admissible paths have identical raw half-gaps modulo 2^k iff their indexed positions agree modulo 2^(k+1), by cumulative sum. Take their half-gap differences divided by 2^k, mod 2. These are next-bit differences, exactly the incidence of the bit of the scaled position difference.

For rank i let A_i be the candidate set between earliest/latest bounds for the original chart. Define V_i={v_2((a-b)/2):a,b in A_i, a!=b}. For all pairs agreeing on their lower k bits (over all lower charts), the F2 span of next-bit differences is precisely

    span {e_(i-1)+e_i : k in V_i},

so its dimension is #{i:k in V_i}, *not* generally the number with v2(g_i)=k. Necessity follows from telescoping and the common lower chart. Sufficiency: choose a pair a,b at rank i of exactly the required valuation, with the same earliest prefix and latest suffix. Their two tapes agree everywhere else, including all lower bits, and produce exactly the named edge. Independence is the primitive incidence chain.

If an actual entire lower chart is supplied, restrict the candidate at each rank to its prescribed mod 2^(k+1) residue and recompute earliest and latest. The exact same theorem applies with the restricted A_i. Equivalently the live rank is one with both possibilities for the next position bit. A fixed bank of physical next-bit position reads that determines the complete next chart for every compatible tape needs every live rank, by the identical-prefix/suffix witnesses, and reading exactly those ranks suffices. No restriction on actual ordering correlations is dropped. This is a worst-case fixed-bank statement, not a lower bound against adaptive physical queries or a nonlinear encoding of the language.

## Wheel 2203: actual prefix of 1,048,576 half-gaps

For all lower charts possible within the original mod-4 language, the successive rank dimensions are
    k          1      2      3      4     5   6  7
    rank    61511  31476  13292   3900   604   8  0.
Compare the first Smith valuation counts of the raw affine lattice:
            61511  24502   8889   2193   228   1  0.
Thus equality of low bits is not obtained by just selecting a single valuation from the coarse lattice: 6,974 extra potential second-level directions occur when another allowed rank pair has a deeper first difference. It is the *set* of pairwise valuations rather than their minimum that controls the physical conditional problem.

For the successive *true indexed lower charts*, the exact fixed-bank census is

    position modulus    ambiguous ranks   live next-bit rank   max choices
          4                    97324            61511               7
          8                    26349            17613               5
         16                     7606             6011               3
         32                     1472             1337               2
         64                      132              131               2
        128                        1                1               2
        256                        0                0               1

The single surviving rank at modulus 128 is 566212. This yields 86,604 individual binary position reads along the actual refinement path after the original mod-4 word, with no new exact position reads; the entire raw tape is then determined. Each stage is optimal among fixed position-bit banks for its supplied lower chart. This is not a global adaptive lower bound. The 2203 coalescence proof did not need these reads at all; the result instead gives the precise arithmetic information required to recover the tape or condition future wall gates.

Replay: iterate pairs in each original A_i (at most seven candidates) for the all-charts rank spectrum. For the supplied true chart at each stage use greedy earliest/latest after replacing mod-4 mask by the new position modulus, and test the next bit among all choices in that interval. The count is direct from the exact feasible candidate sets.

This is an arithmetic tensor version of survivor-branch versus actual address: the original gcd gives the leading height defect; the complete per-rank valuation mask gives every possible same-lower-chart split, including rare deep alternatives. Ferrers cumulative sums and Rule 90 parity tell which raw edge carries the split. Actual wall signs still require the folded language, not just this raw linear read.
