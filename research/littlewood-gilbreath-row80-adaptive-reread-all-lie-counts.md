# Row 80: the sharp adaptive reread budget holds for every number of lies

In the full-47-wheel row-80 fixture, allow repeated interval reads. With t≥1 silently wrong reports and e announced erasures, the sharp adaptive budget for certifying the actual row is **13t+12+e**, with no upper restriction on t. This extends [the sharp result through six lies](https://github.com/eliottcassidy2000/math/blob/beaab9154c56e06369a185e6e0c1aa976f746f07/research/heraclitus-gilbreath-row80-adaptive-reread-sharp-six-lies.md). The new step is to retire a suspect interval after its first matching reread, rather than split the rereads evenly.

## Initial bank

On [Hadamard's 24 signed cuts](https://github.com/eliottcassidy2000/math/blob/7f078d3213ff4dd48ccf6ddcd28f44a08fc9b94e/research/hadamard-gilbreath-row80-fixed-interval-mixed-fault-circulants.md), every bad tape has a nonconstant displacement coloring. A Hamilton cycle on those cuts has distance 2 from any bad coloring, and the antipodal cubic graph has distance 3. Write t+1 as a nonnegative integral combination of 2 and 3. Run that many copies of the corresponding banks. The combined bank has exactly **12(t+1)** reports and at least **t+1 genuine mismatches** on any bad tape. (For t≤22 one may instead use the single degree-(t+1) circulant; repetition removes the degree ceiling.)

Retry each erased attempt. If b is the number of reported mismatches in this initial bank, accept for b=0 and reject for b>t. Otherwise mark the b mismatching reports, retaining each as a separate suspect even if their underlying query is identical. During the next at most t non-erased reports, reread any unretired suspect. **A matching reply retires that suspect; a mismatch does not.** Accept if all suspects retire. Otherwise, after t rereads accept iff at most t−b replies mismatched. Again retry announced erasures.

## Why adaptive retirement suffices

The true tape has already spent b lies in the initial bank, so it can report at most t−b further mismatches; retiring a suspect is always safe on this tape.

On a bad tape let c of the b suspect reports be spurious: their intervals truly match. The initial bank already spent at least

    c + [t+1−(b−c)] = t+1−b+2c

lies, by counting both spurious mismatches and suppressed genuine mismatches. Thus at most b−1−2c further lies remain. Each spurious suspect can give at most **one** matching reread, because it then retires. Each genuine suspect can give a matching reread only by consuming one of the remaining lies. Therefore the total number of matching rereads is at most

    c + (b−1−2c) = b−1−c ≤ b−1.

This rules out premature acceptance by retirement of all b suspects. If t rereads are needed, at least t−b+1 of them mismatch, so the bad tape is rejected. The total is 12(t+1)+t+e. This proof applies verbatim to every t and does not presume that the reread schedule sees which suspects were spurious.

## Sharpness

Use the 24 bad witnesses with pairwise disjoint displaced-cut supports. Erase e initial attempts, give 12(t+1)−1 honest reference replies, and pick a witness that differs on at most t of those replies: each interval can distinguish at most two of the 24 witnesses. For the next t attempts, reply truthfully for that witness. The reference can mimic that suffix using at most t lies, and the witness can mimic the earlier reference prefix using its own budget of t lies. Thus (13t+12+e)−1 attempts are insufficient even for exact integer interval sums, closing the lower bound.

With zero wrong replies the appropriate starting point is the separate 14+e erasure law with rereads, not the formula above. This finite read-cost theorem does not settle the corresponding distinct-interval problem or the infinite Gilbreath conjecture.
