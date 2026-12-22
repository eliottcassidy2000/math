# One-heavy MDS bouquet: the middle region closes by Hall uncrossing

2026-12-22. Completes the intermediate-weight region in [Gauss's reserved-shore theorem](https://github.com/eliottcassidy2000/math/blob/fac6a6024792a1a05138102d06d7b8355810baa2/research/gauss-bouquet-one-heavy-output-exact-peak-all-erasure-scales.md) and our [weighted dominant-load theorem](https://github.com/eliottcassidy2000/math/blob/b68e04d7c7ef3c697bb43b1ee3c21e02aa29911c/research/kaczynski-whole-output-bouquet-mds-dominant-group-sharp-peak.md). Exact for one exceptional load and all fault scales; arbitrary unequal light loads remain separate.

Put r unit outputs and one heavy weight h>=1, H=t+1>=2, t=2E+F. The optimal incidence bank has r+H reports and each output occupies H distinct rows. A support collection is legal iff every nonempty set J of outputs has union size >=|J|+t, the Hall condition for any t lost reports. The weighted peak is B; for integer leaf loads the number of physical vertices per report is 1+2B.

## Result

Let b0=1 for H<=r, and b0=ceil(r(H-r)/H) for H>r. For integer h>=1, the exact minimum peak is

    B* = max{h+b0, ceil[H(r+h)/(r+H)]}.

The second term is simply the rounded average TOTAL load; the first is Gauss's minimal reserved-shore peak. No further obstruction survives. For arbitrary real h>=1, the exact minimum is the smallest B>=h such that

    b=min(r,floor(B-h)) >= b0,
    c=min(r,floor(B)),
    H b + r c >= r H.

These are necessary capacity conditions, and the theorem proves sufficiency. In particular r=20,H=10,h=2 costs exactly 8, improving the previous intermediate upper bound 10. The t=0 or r=0 cases have peak h.

## 1. Transfer lemma (any two unequal column degrees, not just extremes)

The balance algorithm of [Dau, Song, Dong and Yuen, Balanced Sparsest Generator Matrices for MDS Codes (2013)](https://arxiv.org/abs/1301.5108) establishes a legal bit exchange from a maximum-weight column to a minimum-weight column. The following short tight-set argument gives the version needed for *any* pair of report rows A,B with deg(A)>deg(B).

For a candidate output i containing A but not B, attempt to replace just A by B in its support. If this violates expansion, there is a witness J={i} union I_i where the union was exactly tight and loses precisely A. Therefore:
- I_i nonempty, every output in I_i avoids A, and some output in I_i uses B;
- U(I_i) has size |I_i|+t and contains S_i minus {A}.
Indeed the original union is |I_i|+1+t; A was unique to i in that union, and the expansion of I_i must hold separately.

For two distinct bad candidates i,j, I_i and I_j cannot intersect. Otherwise union submodularity and expansion on their nonempty intersection give
    |U(I_i union I_j)| <= |I_i union I_j|+t.
Adding i and j adds at most the SINGLE report A, since all their other positions already lie in the union. Neither i nor j belongs to either witness, because they use A. This violates the original expansion for the expanded set with two new outputs.

Thus the obstructions of distinct bad candidates are disjoint, each containing a distinct output using B but not A. If *all* candidates were bad, the number of outputs A-but-not-B could not exceed B-but-not-A, contrary to deg(A)>deg(B). Hence at least one incidence transfers with all cuts preserved. This proof also covers a one-unit difference in degrees.

## 2. Closing the two-shore middle

The heavy support has H rows, the outside shore r rows. Start with Gauss's legal bank realizing exactly b0 as maximum number of lights on a heavy row. The explicit construction is in the linked proof: for H<=r shift the last positions of t cyclic intervals to dedicated heavy rows; for H>r put every light on all r outside rows and distribute H-r additional incidences on the reserved shore by balanced cyclic starts.

Take any candidate B satisfying the capacity conditions. All heavy rows initially fit their allowed b. If an outside row A is overloaded (degree>c), there must be some row B' with residual capacity for a light incidence, since the total light mass is exactly rH and capacity is at least that. If B' is outside, its degree<c<deg(A). If B' is on the heavy shore, its total (unweighted) degree is 1 plus its light degree, hence <=b when there is residual capacity. Since h>=1 and an outside overloaded row exists only if c<r, one has b<=c−1. Again deg(A)>deg(B').

Use the transfer lemma. It moves a light output because A is outside the heavy support, so the heavy support remains fixed. Destination was below cap, hence the sum of outside overloads decreases by one, and heavy caps remain satisfied. Repeat to termination. This gives a legal support pattern fitting every candidate B, not merely the majorized total loads. Generic rational full-spark coefficients exist by the same Hall polynomial argument as before.

For integer h, any B must be >=h+b0 and the rounded average total H(r+h)/(r+H). Conversely if B satisfies both and B<r, the unclamped capacity inequality is exactly (r+H)B >= H(r+h). If B>=r, all r outside slots can hold r lights and the reserved capacity b>=b0 already supplies any deficit r(H-r). Thus the two simple lower bounds suffice and give the formula.

## 3. Broader consequence: all possible unweighted degree lists

For q outputs at H positions each and n=q+H−1 reports, a prescribed integer degree list d_i is realizable by a legal support bank iff

    1<=d_i<=q,    sum d_i=qH.

Necessity uses full expansion on all outputs, the column count and the exact incidence mass. Start with H−1 common rows used by all q outputs and q private rows used by one each. Its degree list (q,...,q,1,...,1) majorizes every admissible list. A finite sequence of unit Robin Hood transfers from larger degree to smaller degree realizes any dominated integer list up to row permutation. For completeness, sort current list and target descending. At first excess index i choose the first later deficit j; the transfer is possible since current degree at i exceeds that at j by at least two, all intervening prefix excesses are at least one, and sorted rearrangement retains majorization. The L1 distance to target decreases and sorting cannot increase it. Apply the legal transfer lemma at each step. Thus exact degree feasibility here is just the bounded simplex of integer shares, despite the exponentially many Hall cuts. This does not extend automatically to arbitrary weighted degree vectors.

## 4. Exact controls

For r=1,...,9, H=2,...,10, integer h=1,...,8, implemented both reserved-shore starting patterns, greedy transfer and the proposed bound. Tested EVERY nonempty Hall cut after each candidate transfer and verified the achieved optimum by the closed formula. All 648 instances passed, with 833 successful moves. In 104 instances the exact peak strictly improves the previous reserved-shore upper bound max(h+b0,min(H,r)). This is exhaustive for the declared parameter range but is not the reason the general theorem holds.

## Three earlier archive routes

* [Project11 cyclic price majorization](https://github.com/eliottcassidy2000/math/blob/510e26c407e0381951adb137ac9dc704861260c8/research/project11-cyclic-price-majorization-five-through-eight.md): all sorted partial sums, rather than a scalar mean, govern a legal comparison; here unit majorization transfers actually realize every admissible degree vector.
* [Erdős600 two-parent Hall gauge degree uncrossing](https://github.com/eliottcassidy2000/math/blob/510e26c407e0381951adb137ac9dc704861260c8/research/erdos600_hall_two_parent_gauge_degree_uncrossing_20261214.md): intersection/union closure of tight cuts lowers a rank obstruction. Here overlapping tight failure witnesses would break the preceding Hall cut, giving an exact positive swap.
* [Rule126 column transport versus stationary count](https://github.com/eliottcassidy2000/math/blob/510e26c407e0381951adb137ac9dc704861260c8/research/rule126-column-transport-bottleneck-versus-move-count.md): preserving all stationary labels can force a worse peak. Here the heavy shore is kept fixed, but light incidences can move between rows to attain the rounded-average peak without expanding the graph.

This solves a specific weighted incidence resource problem; no assertion about actual prime paths, absolute shtuka, or arbitrary physical bouquet optimizers.
