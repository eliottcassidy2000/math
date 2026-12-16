# Exact adaptive full-recovery capacity of the single-front collar

In the [cold-collar model](https://github.com/eliottcassidy2000/math/blob/7c8bb39bea40bd37ca1efea80e4f2d1db251082f/research/gilbreath-dyadic-single-front-adaptive-physical-tap-budgets.md), after n provisional spend reports and with at most one lie overall, full recovery needs exactly the least q with

    n + q + 1 <= 2^q.

This holds for n>=3 and counts extra taps after the spend reports. Use only the front prefix parities and the independent cold-edge total parity. No physical tap is read twice. For example, four extras recover up to eleven spends, rather than only seven with a total-first search. This recovers the spends given a collar; it does not assert the prime array supplies the collar.

## Lower bound

Normalize future responses by the provisional word. The alternatives are no spend flip, with one lie available, or one flipped spend at any of n positions, with no lie available. In any depth-q recovery tree pad shorter transcripts with formal zeros after termination. The no-flip alternative occupies at least q+1 distinct transcripts unless its honest path terminates early. In the early-termination case, pad that path with arbitrary binary symbols instead: if its length is l, the honest transcript has 2^(q-l) extensions, and each of the l distinct first-lie transcripts has at least one extension in the no-flip outcome. Thus no flip still occupies at least 2^(q-l)+l >= q+1 transcript slots. The n flipped positions occupy different slots outside those. The resulting lower bound even allows arbitrary queries.

## Matching strategy

Partition the n ordered positions into at most q consecutive chunks in order, allowing zero padding chunks, with chunk j of size at most 2^(q-j)-1 for j=1,...,q. These capacities sum to 2^q-1-q. On the all-zero branch query the front at each successive nonempty chunk's right boundary. If all answers are zero, certify no flip; every true flipped position would have tested positive no later than its chunk.

If the first positive is at chunk j, the remaining candidates are the positions of that chunk and the no-flip case. The lie is spent in every candidate. Order no-flip last. Every internal boundary of the chunk is still available at a fresh front cell. The independent cold-edge total supplies the boundary immediately before no-flip, even though the corresponding front or another total may have been used. Binary search in that ordered set takes at most q-j taps, since its size is at most 2^(q-j). Skipping empty chunks cannot increase the cost. No cold-edge query is needed on the all-zero branch.

The information bound is the same sphere-volume inequality as a binary single-error code, but here it is attained adaptively by an ordered staircase of chunk capacities. The extra total channel acts as a fresh right endpoint, not as a first-stage locator.
