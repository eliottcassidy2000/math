# The signed (110)^k ascent has an exact joint cooling clock

This starts from the [signed table and return atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/856e86eb0c6ddfd7bbe3dc5c7eefceb8f86a1377/abstract-concepts/collatz-signed-table-overlap-and-return-quotient-spectrum.md), [late joins](https://github.com/eliottcassidy2000/math/blob/f62c9092735d6d1943cbe561aba5ff2c501b159b/research/collatz-late-joins-double-exit-and-table-seam.md), and the [first coefficient crossing and carry envelope](https://github.com/eliottcassidy2000/math/blob/f62c9092735d6d1943cbe561aba5ff2c501b159b/research/collatz-first-coefficient-crossing-sharp-carry-envelope.md). It is an independent preparation result, not a claimed result for an assigned Principia part.

Use shortcuts T_s(x)=x/2 on even inputs and (3x+s)/2 on odd inputs, s=±1. For k≥1 and positive m, start at x_s=8^k m−5s. The word 110 repeats k times. In the coordinate x+5s each block multiplies by 9/8, so its spill is y_s=9^k m−5s. Both rails stay strictly above their own starts after every step of this ascent: the block increases at its end in the shifted coordinate, and its two odd steps increase at these inputs.

At the same m, y_−−y_+=10. For even m both spills are odd. For odd m precisely one spill has valuation 1 and the other has valuation at least 2. There is no common seed index with two even cooling steps on both rails.

Allow different indices m_+,m_− and write d=m_+−m_−. For at least h even steps on both rails the exact offset condition is
`d = 10·9^(−k) mod 2^h`.
Conversely every such offset is attained: choose m_− on its required dyadic class, then take it arbitrarily large and set m_+=m_−+d. For exactly h even steps on both rails, use the same formula modulo 2^(h+1), and choose m_− so that its spill is 2^h modulo 2^(h+1).

For h≥4 the clock visits each of the 2^(h−4) residues d≡10 mod 16, once per period. Indeed the order of 9 mod 2^(h−1) is 2^(h−4): squaring gives v₂(9^(2^j)−1)=j+3, by factoring the difference of squares and observing 9^(2^j)+1≡2 mod 8. Dividing d by 2 reduces its orbit to a multiplicative orbit modulo 2^(h−1), and the period count exhausts the indicated residue class. The least possible absolute offset across the clock is 6 (d=−6), never 0 or 2. For a fixed k the unique centered representative is the least absolute feasible offset. This is a separate register from the mod-19 overlap of the older table pages.

For a height test, after j cooling steps the difference from the original start, multiplied by 2^j, is exactly
`(9^k−2^(3k+j))m+5s(2^j−1)`.
So for each k, for sufficiently large m the first cooling drop occurs exactly at depth floor(k log₂(9/8))+1, if that many even steps are available. This keeps the carry distinct from the dyadic phase, and rules out identifying first descent merely from the presence of a long shared symbolic ascent. It is not an exclusion of longer joins after the spill and not a proof that every start descends.
