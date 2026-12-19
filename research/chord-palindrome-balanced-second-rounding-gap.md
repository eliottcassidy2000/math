# The second gap in the balanced palindrome Hamilton code

In the [sharp rounding theorem](https://github.com/eliottcassidy2000/math/blob/8f6d2576dbf7e915b5615531b37b24a403993e89/research/chord-palindrome-balanced-sharp-rounding-distance.md), restrict to half-words of length 2m, weight m and first bit 1. For m≥4 the **second smallest distinct positive separation** is 9·2^(m−2)−2. It too occurs for a unique pair. Therefore dropping either member of the unique closest pair gives a code with this larger exact minimum distance; the two critical pairs are disjoint. Both collars preserve the result.

Put q=2^(m−2). The lowest distance is 6q−2. A nonconsecutive pair costs at least 12q−4>9q−2, so only consecutive balanced pairs matter. Use the same pivot notation L 0 1^a 0^b → L 1 0^(b+1) 1^(a−1), with B=2z+1, z the prefix L stripped of its leading one.

* For a≥3, or a=2 and b≥1, the even addresses immediately to the right of the pivot alone cost at least 3·2^(m+a+b−3)≥12q, by the earlier proof.
* For a=2,b=0, that right-hand even increment costs at least 12B+2, and the separate pivot-crossing increment costs at least 3B−1. Since B≥2^(m−2)−1=q−1, these two already cost at least 15q−14>9q−2 (the weaker bound is enough).
* For a=1,b≥1 the first elementary increment costs at least 6·2^m−16>9q−2.
* For a=1,b=0 the gap is 3B−1+2d, with d the last bit of L. Its stripped prefix z has weight m−2. The least value is q−1; the second least is q+q/2−1 (move only the highest of the low consecutive ones up by one position). Both end in 1 since m≥4. At the second value the gap is 9q−2. Any larger z raises 3B by at least six, while the last-bit term can only save two, establishing uniqueness.

The second pair consists of this second prefix followed by 01 or 10. It differs in its common prefix from the closest pair, so removing either closest codeword does not remove the second witness. Omitting one bad codeword thus gains exactly 3q in guaranteed minimum distance. This concerns the balanced palindromic subclass, not arbitrary central words or general Chan–Pak coverage.
