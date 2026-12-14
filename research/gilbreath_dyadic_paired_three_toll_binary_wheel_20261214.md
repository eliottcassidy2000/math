# Three-toll dyadic words: a complete parity atlas and a two-prime exclusion

Build on [Shannon's two-toll rigidity](https://github.com/eliottcassidy2000/math/blob/3084301562f99f752ab0629af91e0f6c045e0794/research/gilbreath_dyadic_paired_two_toll_rigidity_20261214.md) and the [source/reflection budget atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/50548986180d0397e87cc12b00cdbfa5e3ad7183/abstract-concepts/gilbreath-prime-rib-reflection-and-source-budgets.md). Three units of budget on each end leave only a quadratic-size set of parity templates. In the two-height model this yields a sharp-in-length exclusion on actual primes.

## Exact parity atlas

Divide the inner half-gaps by their common factor m, giving positive integer word g of length 2^k. The normalized staying costs are the sums of the absolute-difference edge columns from the two ends. Let S,T be the supports of the same columns reduced mod 2, including the top entry. In binary address coordinates the lower subset transform P sends the top parity word to S, by Lucas. Reversal complements every address bit. Since P is its own inverse and the one-bit identity PRP=P^T tensorizes, T is the symmetric difference of the submask sets of the elements of S.

An edge with support S costs at least |S|+2−2[0∈S]: the first gap is positive even when its bit is zero. If g has only the heights 1 and 2, this expression is the exact cost. The support pairs meeting both lower budgets of three are precisely the following list, with a,b distinct powers of two below the width:

    ∅, {0}, {a}, {0,a}, {0,a,b}, {0,a,a+b}, {0,b,a+b}.

The last three entries use each unordered pair {a,b} once. Thus there are exactly 2+2k+3 binom(k,2) compatible parity patterns, each realized with both costs at most three by the unique binary-height lift.

To check completeness: if 0∉S there is at most one mark. A mark a contributes 2^popcount(a) to the other edge with its zero bit on, forcing popcount(a)=1. If 0∈S and there is just one other mark, its submask set loses the zero bit, so the opposite budget forces that mark to have one bit as well. With S={0,x,y}, the size of T is 1+2^popcount(x)+2^popcount(y)−2·2^popcount(x&y), with the zero bit on. Incomparable masks permit at most two nonzero terms in their submask symmetric difference only when both are single bits: if x and y are incomparable, each exponent exceeds popcount(x&y) and the difference is at least the larger power of two. For nested masks one must subtract two successive powers 4−2. These exhaust all cases.

## A wheel using only 5 and 7

Let the normalized word belong to {1,2}, and assume 5 and 7 do not divide m. If eight or more dyadic gaps are between primes greater than 7, both normalized costs cannot be at most three.

Restrict to the first eight gap sites by setting all higher index bits to zero. The list is closed under this operation, since terms containing a higher bit vanish in the inverted parity word. At eight sites there are 17 possible supports. Modulo 5, take all nine partial sums of the gap word, starting at zero. Since 2m is invertible, hitting every class would force one of the nine actual primes to be divisible by 5. Only supports {0,1,3} and {0,2,3} avoid a full set: their gap words are (1,2,1,1,1,2,1,1) and (1,1,2,1,1,1,2,1). Both hit every class modulo 7. Hence at least one of the two charges is at least 4m for the full dyadic word. Nothing requires the enclosing run itself to be maximal.

Hand-sized enumeration for the wheel: build supports ∅ and {0}; for each a in {1,2,4} include {a},{0,a}; for each a<b include the three double-bit entries above. For i=0,…,7 calculate g_i=2−(number of s∈S with i&s=s mod 2). Scan the nine cumulative sums mod 5 and 7. The output is 17→2→0. Length four cannot replace eight: consecutive primes 2393,2399,2411,2417,2423 yield normalized gaps (1,2,1,1) at m=3, spending exactly 3m on each side.

**The binary-height guard is essential to this argument.** Positive integer edge budgets constrain only the parity template, not the lifts of the gap heights. For example (1,1,2,2,3,3,2,2) has both normalized costs ≤3 and its partial sums omit residues modulo 5 and 7. No claim here about its realization as consecutive primes. No wall-spine positioning follows.
