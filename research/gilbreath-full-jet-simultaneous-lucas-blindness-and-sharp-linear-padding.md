# Simultaneous Lucas blindness makes the linear padding exact for full Gilbreath jets

Fix a depth d with at least two set bits and a dyadic carrier N>d. The N target sites lie in one strictly increasing integer tape. Allow P_L actual guard sites on the left and P_R on the right, with no wrap and no assumption on their values. Each allowable start can be queried at most once. A query may give the entire eventual polynomial apex, including all signed magnitudes and all degrees. Set

    S = {s : s is a binary submask of d} = {s_0 < ... < s_{h-1}}.
    r = 2e+f+1.

For correction of e wrong whole jets and f flagged erasures, **both guards must have length at least s_(r−1)**, and that much on each side suffices using all allowable starts. If r>h there is no finite padding that suffices. These are exact statements for deterministic fixed banks and arbitrary increasing tapes. The padding lower bound also holds for deterministic adaptive querying: even reporting every possible window with the indicated faults does not distinguish the two tapes. At d=41, only eight sites per window can carry information in the worst case; eight guard sites on each shore are necessary and sufficient to correct one wrong report at this unchanged depth. At d=5 the sharp guard is four sites, not one. This counts padding, not an optimal number of queries once padding is allowed.

## One simultaneous witness, even with the full jets

The [strict single-apex construction](https://github.com/eliottcassidy2000/math/blob/ffbf68affc6260cfb8bc971d3a575bd25d2b7c24/research/heraclitus_gilbreath_strict_apex_sharp_lucas_support_all_widths.md) uses position-defined signed difference stages to realize the translation-invariant linear operator

    ∏_(j a set bit of d) (E^(2^j)−1)

with first-stage signs positive. Apply those *same* sign arrays to an entire extended tape, restricting them at the natural boundaries of each intermediate row. The identities apply at every valid start, not just at one apex. For completeness the signs build E^(2a)−1 from two E^a−1 blocks using the diagonal multiplier (−1)^floor(i/a), which anticommutes with E^a. The first two ordinary difference stages stay intact by starting with two factors, expanding each as (E−1) times its sequence of lower-power plus factors; these plus factors are conjugates of the available minus factors. The remaining minus factors can be appended with their input signs absorbed in the last preceding stage. Backwards integration of the prescribed signed increments, beginning with a top row of all ones and adding a large constant at each layer, realizes every comparison strictly on the extended board. It produces a strictly increasing tape because the first-stage signs are positive.

Consequently *every* full jet on this one open chamber has precisely support j+S at start j. Taylor expansion shows that increasing offsets and their sufficiently far translated polynomial images are in the same sign chamber (after a global negation when the leading coefficient is negative). Polynomial moments therefore have the stated common stencil. Dilate this integer witness to allow a one-unit change at any one target site without leaving the chamber. A query changes only if its translated submask contains that site, even if the observer uses the entire eventual profile. No separate choice of chamber per window is needed.

Conversely, on every increasing tape the odd coefficients of a full jet identify the slots j+S: recover its signed finite measure by moments, reduce coefficients mod 2, and sort the remaining support by value to name their ranks. If a chamber is not strict, choose compatible stabilized signs by first scanning translated monomials of increasing degrees: a single sufficiently high degree detects the first nonzero moment at every node, since a putative stencil on at most d+1 sites has some nonzero moment by degree d. All monomial jets of degree at least d use these same signs eventually (the first nonzero input moment governs their comparison). Their coefficients recover all moments by taking arbitrarily high powers; even a single such monomial of degree 2d+1 gives moments 0 through 2d+1. Thus nailing down fewer than r odd-support incidences through a target site is fatal on the simultaneous sparse chamber, while r incidences everywhere suffice by majority. For necessity, erase up to f of the differing coordinates of the complete bank transcript and split the rest between the two hypotheses with at most e replacements each. All remaining transcripts can be identical, including for an adaptive reader. This extends the [cyclic support-only lower bound](https://github.com/eliottcassidy2000/math/blob/6c248ae50930df171249674aee05c3d1fdbdb859/research/gilbreath-polynomial-apex-lucas-window-tilings-and-faults.md) to full jets on a finite line, not to cyclic sign schedules.

## The two shores control the minimum

At the left target endpoint no relative offset larger than P_L can be used, and at the right endpoint none below d−P_R can be used. By symmetry d−S=S, this gives the claimed necessity. For sufficiency shorten both guards to P=s_(r−1). Put m=N−1−d, the sum of missing bit weights. The offsets that can report site x are exactly the submasks in the inclusive interval [x+P−(m+2P), x+P]. If the left endpoint is at or below zero, this includes the first r submasks. If the right endpoint is at or above d, it includes the last r by symmetry. In the remaining case both interval endpoints are interior, and the left endpoint is at most d−P.

Let c_b be the number of set bits below a missing bit b of d. In order from smallest to largest, the submasks arise by inserting zeros into consecutive binary integers, with exact formula

    s_i = i + Σ_(b missing) 2^b floor(i/2^c_b).

This identity follows by inserting each missing position in order from low to high (the quotient ignores already inserted lower zeros). Thus

    s_(i+r)−s_i ≤ 1 + m + s_(r−1)

whenever i+r<h: use floor((i+r)/q)−floor(i/q) ≤ 1+floor((r−1)/q) in every missing-bit term. If s_i is the last submask strictly left of the reporting interval, then i+r<h because its left endpoint is at most d−P=s_(h−r). The next r submasks land inside the interval, by the displayed bound and integrality. This proves the minimum multiplicity occurs at a shore. A direct enumeration at every depth 1–249, all equal pads 0…d, and the smallest dyadic carrier, checked the incidence formula on all 31,374 depth/pad pairs, including the parity-only incidence formula at power-of-two depths (where the full-jet simultaneous sparse construction used here does not apply).

The archive's marked [Rule 90 carrier](https://github.com/eliottcassidy2000/abstract-structures/blob/991fc0e3e2bb7a77b25aa6c2660af8f392ec056a/abstract-concepts/rule90-one-neighbor-retains-the-stable-clock.md) supplies the odd support; backwards integration is what lets one adversarial tape attain that support across all windows at once. The guards are real extra inputs, not a fake seam or a supplied height. Neither the sparse chamber nor its ambiguity is asserted to occur in a consecutive-prime block, and no leading-column proof follows.


## Exact query cost on the full-jet four-slot family

Let a≥2 be a power of two, d=a+1 and N=2a. The odd support is {0,1,a,a+1}. The sharp fixed numbers of **distinct** queries, even allowing as much linear padding as desired, are as follows; each is attained already at the minimum padding above.

| Required reports r per site | Queries on the line | Minimum symmetric pad | Queries on the circle in the indexed support model |
|---:|---:|---:|---:|
| 1 | a/2 | 0 | a/2 |
| 2 | a+1 | 1 | a |
| 3 | 2a+1 | a | 3a/2 |
| 4 | 3a+1 | a+1 | 2a |

The four rows respectively handle no faults, one erasure, one overwrite (or two erasures), and one overwrite plus one erasure (or three erasures). Every full-jet lower bound uses the same simultaneously sparse chamber, so exploiting weights cannot lower the worst-case fixed budget.

For r=1, the even starts 0,2,…,a−2 tile the carrier. For r=2 the counting lower bound a would require that every query place all four of its visible sites inside the target. Then only start 0 could cover site 0; this contradicts twofold coverage. Starts −1,…,a−1 give twofold coverage: the initial range covers both target halves by the neighboring intervals of length two and their a-translates. For r=4 one must read all four windows incident to each target site. Their union of starts is exactly [−a−1,2a−1], of size 3a+1.

For r=3, write starts as three rows indexed by w=−1,0,1, with column j in 0,…,a−1 and start wa+j. For each disjoint column pair (2k,2k+1), the target in its right column in the first half requires at least three starts in rows (−1,0) of that pair; the target in the second half requires at least three in rows (0,1). Together the pair must use at least four starts. At equality it uses both middle-row starts and one from each outer row. This already forces at least 2a reads. Equality overall would leave no read outside these rows. Target 0 would then force both outer-row starts −a and −1, since its only available three starts would be −a,−1,0. In row −1 this would mean the first column pair has bits (1,0) and the last has (0,1); for a=2 those are the same pair, already impossible. At each boundary between column pairs, the intermediate target in the first half rules out the transition (1,0) to (0,1), since it would see two consecutive zeros in row −1. So equality is impossible for any a. The upper bound reads the whole middle row and the even columns of both outer rows, plus start −1. The within-row inequalities and the two targets in column 0 are then satisfied, and the rightmost row-1 start is at most 2a−2 as required by pad a.

The cyclic comparison follows either by the [Lucas bank construction](https://github.com/eliottcassidy2000/math/blob/6c248ae50930df171249674aee05c3d1fdbdb859/research/gilbreath-polynomial-apex-lucas-window-tilings-and-faults.md) or by taking r distinct cyclic shifts of the clean tiling by the four support offsets. On the line the one-overwrite gap is a/2+1, growing without bound even with extra padding. This is not the [cyclic odd-radix overlap obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/1a153c0c83fd448fc436a587c5eb3bb0fd605889/research/gilbreath-odd-lucas-clique-cover-and-unbounded-rounding-loss.md): here the forced endpoint phase prevents exact filling, even in radix two. It is the marked endpoint counterpart of the atlas's [change-of-size seams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md). The four explicit banks were directly replayed for a=2,4,8,16,32. These are fixed-budget formal results, not adaptive read minima or claims about consecutive-prime occurrence.
