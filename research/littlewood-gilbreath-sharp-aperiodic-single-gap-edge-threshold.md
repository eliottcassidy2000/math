# Sharp aperiodic single-gap budget on an exposed edge

The [four-prime 7-wheel replay](https://github.com/eliottcassidy2000/math/blob/a4ba7440ffa99287fbb8884c8762b928f5fd6661/research/fermat-gilbreath-four-large-primes-sharp-40-and-even-spacing.md) uses a periodic right reference column to price one long merged gap. The *threshold for a single edge at a prescribed fold* needs no periodicity at all.

Write a half-gap row as (L,g_0,g_1,…), and take r folds of adjacent absolute differences. Let b_t be the first entry at fold t of the untouched half-row (g_0,g_1,…). Set S_r = b_0+…+b_(r−1). The greatest initial integer L yielding an edge at most K at fold r is **K+S_r**, for every nonnegative integer K. In particular all larger L yield an edge exactly L−S_r>K. The recursion is H_(t+1)=|H_t−b_t|. For L≥S_r, all the subtractions have nonnegative arguments, so H_r=L−S_r; this establishes both the upper bound on all possible passing L and attainment at the endpoint. Below the threshold, pass/fail need not be monotone. Equivalently, the upper endpoint of each backward interval increases by exactly b_t; the lower endpoints can split.

Suppose the only information about the r supporting half-gaps is a≤g_i≤G, where 1≤a≤G. Then the greatest threshold over *all* these references is exactly

    K + G + (r−1)(G−a)     (r≥1).

Indeed b_0≤G, the first folded tail is in [0,G−a], and every further fold stays there. Equality holds on (G,a,a,…): its first fold is (G−a,0,0,…) and that edge stays constant. Thus **2+G+(r−1)(G−a)** is the sharp one-sided threshold: every L at or above it stays nonbinary on the exposed edge through fold r for every such reference; one unit below it can be binary at fold r. This controls an exposed edge, not an interior site whose dependency cone meets other modified gaps.

If the reference eventually becomes binary, its later b_t are in {0,1}. Once H_t≤1 after that point it stays binary. With sufficient initial excess to stay above 1 through the transient, the exact first binary fold on the exposed edge is the first t for which S_t≥L−1, whether or not the reference is periodic. For actual prime gaps one would need to bound the cumulative drive of such a reference and then connect that edge to the prime-2 wall; neither follows from this certificate.
