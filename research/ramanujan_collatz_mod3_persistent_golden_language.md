# The persistent Collatz mod-3 seam has Fibonacci growth

The [common table quotient law](https://github.com/eliottcassidy2000/math/blob/ecd56f132d64be2cb4fa31f2d3e80c7b97225217/research/ramanujan_signed_collatz_table_common_quotients.md) shows that a persistent odd quotient greater than 3 admits only decreasing odd-to-odd moves; 3 alone permits one halving. The remaining seam admits every finite word of odd halving depths but its set of possible indefinitely marked starting heights is sparse: on **either** sign rail, at most O(X^(log₂ φ)) such heights are ≤X, where φ=(1+√5)/2 and log₂ φ≈0.69424. This counts persistence starting at the marked odd height, not arbitrary orbit segments or every starting height with a momentary mark.

## Exact binary language

Write the shortcut step as n/2 on even n and (3n+σ)/2 on odd n, with σ=±1. Its length-L branch words are in bijection with residues modulo 2^L, on both rails. For each legal length-j word, the two lifts of its seed residue differ by 2^j, so the next iterates differ by the odd integer 3^s, where s is the number of preceding odd steps. They take opposite branches. This proves the bijection inductively, including at every prefix.

Between successive 1s in the parity word the distance is the halving exponent j on that odd-to-odd move. A factor 3 of both table labels on such a move requires j odd. Conversely, if the starting label is divisible by 3, an odd j guarantees that the next odd-source label is divisible by 3. Thus after the initial 1 the allowed gaps contain an even number of 0s. A word ending before the next 1 may have a pending unmatched 0.

State E (even zero run) permits 1→E and 0→O. State O permits only 0→E. This is the Fibonacci adjacency matrix [[1,1],[1,0]]. Equivalently, the strip after the initial 1 is tiled by 1 monomers and 00 dimers, with a pending last 0 allowed. The number of length-L prefixes beginning with 1 is exactly F_(L+1), with F_1=F_2=1. All are compatible with the starting mod-3 mark by CRT. Hence for L=ceil(log₂ X) the surviving starts inject into these prefixes and are bounded by F_(L+1). The familiar golden ratio here comes from the same monomer/dimer recursion as Zeckendorf choices; there is no claim that the Collatz height itself equals its parity word’s Fibonacci sum.

## Exact finite survival and what it cannot prove

For a fixed number t of completed odd-to-odd moves, conditioned on an odd marked seed, the natural density of maintaining the mod-3 mark is exactly (2/3)^t. The cylinder for a prescribed exponent list j₁,…,jₜ has relative dyadic mass 2^−(j₁+…+jₜ) among odd starts: the word fixes the intervening bits and the final 1. Odd congruence 3 does not affect this cylinder measure. Summing over all positive odd j gives 1/2+1/8+…=2/3 per move. The same density for integer seeds follows by truncating the exponent sum at any finite depth and bounding the discarded mass by the finite-prefix survivor tails (a run of B zeros has relative mass at most 2^−B at any fixed previous finite word). Equivalently the finite-prefix cylinders partition all but Haar-null infinite zero tails, so lower and upper finite-cylinder approximations squeeze the integer density.

The φ bound does not prove that the exceptional infinite integer set is empty. It also does not control a divergent orbit that repeatedly loses and regains the mod-3 mark. It converts the only persistent seam not covered by monotone descent into an explicit low-entropy language.

Replay: 131,070 residue/sign checks through L=16, directly iterating both shortcuts and rejecting each even gap between observed 1s.
