# A long positive plateau forces named splits

The new [range-plus-one examples](https://github.com/eliottcassidy2000/math/blob/22792189c65822311b745a219bc183319f1eb03f/research/littlewood-gilbreath-range-plus-one-depth-four-ramp.md) can make positive plateaus arbitrarily long as admissible offset words. They cannot keep the same line marks for free. This connects the plateau problem to the [peak budget](https://github.com/eliottcassidy2000/math/blob/9306ca454276592fceb4977d598cbf8413b6754a/research/euler-gilbreath-peak-budget-four-lines.md).

Suppose a row has L consecutive entries equal to q>0 and its parent on those positions and the one extra position has range at most H. Put m=floor(H/q), necessarily m≥1. To carry the same line from each winning parent, and also compute the next row over this plateau faithfully, at least
```
ceil(L/(2m))−1 = floor((L−1)/(2m))
```
of the L plateau cells must be retagged relative to their winner. This is a **local lower bound**, irrespective of earlier tag choices and valid over any field.

Indeed, subtract the minimum of the parent sequence and divide by q, since all successive differences there are ±q. The resulting walk has steps ±1 in [0,m]. Between consecutive peaks (+ followed by −), and before the first and after the last, the walk is a descent followed by an ascent, allowing either piece to be empty. Every such piece has length at most 2m. If there are k peaks, L≤2m(k+1). Each peak creates two adjacent plateau entries with the same winner line. At least one of the two must be changed for their zero difference to be correct. Distinct peaks use disjoint pairs of plateau cells, so they cannot share the payment. The peak-count bound is sharp at the level of the parent walk: use repeated descents from m to 0 and ascents back to m, then a partial last excursion, with precisely floor((L−1)/(2m)) interior peaks. This does not assert that all such parent walks arise at a given depth from primes.

In the extra-one-range case H=q+1 and q≥2 there are only two accessible parent heights, so the compulsory cost is at least floor((L−1)/2). For the depth-four ramp with q=2 and H=3, the predecessor alternates 0 and 2. The period-four plateau can therefore be long in the arithmetic model while forcing roughly one named split per two cells in the geometric compiler. Conversely, with a budget B of retags the plateau length is bounded by 2m(B+1), even if the bare arithmetic model permits arbitrarily long plateaus.
