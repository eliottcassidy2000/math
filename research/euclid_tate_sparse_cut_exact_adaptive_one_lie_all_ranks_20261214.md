# Exact adaptive one-lie cost for every rank-one dyadic support

This completes [Euler's sparse-support finite computations](https://github.com/eliottcassidy2000/abstract-structures/commit/4d101f2546b31f8c212254c1948220bf5686e2bb), [Hadamard's full-support prefix decoder](https://github.com/eliottcassidy2000/math/commit/e451facd498a5a3bf2300b14a69d1645e17423f4), and [Hardy’s large-outside regime](https://github.com/eliottcassidy2000/math/commit/4e812912196071690e316a58cb701cbff7c032c5). The measurement is a physical edge of a *known* rank-one reduced target. With h≥1 supported vertices and k≥0 outside vertices, the informative reads are pair parities inside K_h (global complement irrelevant) and k separate outside bits, each available from an edge to any supported vertex. Outside-outside edges are constant. Allow one adversarial wrong report in all.

Except for h=1,k=0 (cost zero), the exact cost is

    h + 2k + v,   v = least nonnegative integer with
    h−1 ≤ 2^(k+1)(2^v−1)−v.

For h≥2, v=1 iff h≤2^(k+1). For h=1,k≥1, it gives 2k+1. For k=0 it gives the physical-edge sphere-bound decoder. On K5, as support runs from 1 to 5, the costs are 9,9,8,7,7. For h=9,k=1 the exact answer is 13, versus 14 for protecting the two parts independently. Erasures, when known and bounded by e in addition to the lie, add exactly e attempts: repeat erased queries to get the upper bound, and erase the first e attempts for the lower bound.

## Why arbitrary adaptive interleavings cannot beat it

Let m=h+k−1 be the binary dimension and budget m+r. Pad the strategy to that length, and follow its truthful all-zero transcript. Record a new linear basis query whenever it increases the span of previous queries. At the end all m basis coordinates must be present: otherwise two truthful inputs give the same results. The K_h part contributes h−1 basis coordinates (a tree), and the outside part contributes its k separate bits.

A basis coordinate remains suspect until the first dependent query whose expansion in the previous basis contains it. All basis coordinates must stop being suspect: otherwise flipping just that basis coordinate yields the same transcript with one lie. At the i-th dependent query, let b be the rank already acquired and a the number of newly covered basis coordinates. Flip the answer to the current query. The altered transcript has at least (a+1)2^(m−b) compatible words: choose one of the a still-suspect basis coordinates as the previous lie, or use the current answer as the lie; freely choose all as-yet unobserved basis coordinates. All prior dependent answers are respected for the a earlier-lie choices precisely because they are newly covered now. Each candidate has spent its lie, so the remaining m+r−b−i binary queries must distinguish them. Therefore

    a+1 ≤ 2^(r−i).

An outside recheck covers at most one outside suspect and no inner suspects, so k distinct dependent positions must be reserved for outside checks. None can be the last position r, where the inequality forces a=0. Assigning the k outside positions as late as possible maximizes the potential inside coverage, because 2^(r−i)−1 is decreasing. Thus the total inner coverage is at most the sum over i=1,…,r−k−1, namely 2^r−2^(k+1)−(r−k−1). Necessarily r≥k+1 for k>0. If h≥2 at least one dependent query is needed even with k=0. Substituting r=k+1+v gives the formula.

## An optimal physical strategy

First read an inside Hamilton path and each outside bit once, costing m. Relative to these answers the true candidate is either the baseline or one single wrong basis bit. On the undisturbed branch schedule the k outside rechecks in the latest usable positions before the final recovery slot. Use the preceding v slots to test successive contiguous blocks of inside path edges, sizes at most 2^(r−i)−1 in the i-th slot, enough to cover h−1 path positions. A block test is the chord between its endpoints (or a repeat for a one-edge block). After a matching answer those suspect positions are ruled out. After a mismatch the lie is known spent; the remaining choices are exactly the baseline (this answer was false) or one wrong edge in that block. Truthful prefix chords binary-search the ordered list of possible bad positions with the baseline listed last. A mismatching outside recheck leaves just baseline versus that bit flipped, resolved by one truthful repeat. If every check matches, return the baseline. Unused slots can be skipped.

This proof does not assume the lower-bound strategy reads a path first: path-first is only the explicit attaining protocol. It also does not allow arbitrary linear parity masks. Exact minimax independently agrees through ambient rank five, both at the formula and its predecessor, for all 14 nontrivial (g,h) cases tested.
