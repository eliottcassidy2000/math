# Exact cancellation of nearby switch pulses in the cap-three branch budget

The [static cap-three cover](https://github.com/eliottcassidy2000/math/blob/729724f3f7f01a5161dfcb14e252f31fa3b23d3a/research/gilbreath-height-three-exact-xor-and-gate-cover.md) and [sharp separated-switch bound](https://github.com/eliottcassidy2000/math/blob/b1f4c2017a0fba9b35ed251b07c00fe61f39ae4d/research/gilbreath-sparse-switch-exact-sharp-gate-cover.md) leave open what nearby pulses save. Work without boundary truncation (zero padding enough for T=2^m layers), ignoring pins and optional pair-mask edges. Write H_m=2·3^(m−1), the one-switch cover cost, m≥1.

**Results.** For two switches distance d:
- The unique cheapest spacing is d=1, with cost H_m+1.
- For m≥2 the unique next cheapest spacing is d=2, with cost H_m+2. Every odd d≥3 costs at least H_m+3.
- For all even d=2e, the exact cost is 2H_m−4 Ω_(m−1)(e), where Ω is the two-mask Lucas overlap defined below. At d=2^q≤T with q≥1 this is H_m+2·3^(q−1).

More generally, the exact joint cover cost for r switches on a common parity rail is computable by a digit carry program with O(m r 3^r) elementary state operations, rather than generating T rows. That program is for the untruncated model parity word; it does not certify the cap or its occurrence on prime data.

## Pairing rows before taking a cover

Let D=1+S over F_2 and let the even-aligned switch tape be a dilation by two of b. At row 2u it is the dilation of D^u b, so all nonzero edges are separated and each costs one covering vertex. At row 2u+1 each such edge becomes an adjacent pair, and selecting their common vertices meets the entire support. Matching sharpness follows from the even length of every run of edges. Thus the exact cost across the pair of rows is twice the Hamming weight of D^u b.

For two pulses on this reduced rail the Hamming weight is twice the stencil size minus twice the overlap. Put Ω_M(e)=sum_(u<2^M) |{x : x and x+e are bitwise submasks of u}|. This gives the exact even formula. Its two-state computation, least significant digit first, is the (0,0) entry in the ordered product of
```
M0 = [[3,0],[1,1]],    M1 = [[1,1],[0,3]].
```
Choose each x-bit, carrying the addition of e and recording its resulting x+e bit. When both bits vanish we have two choices for the u-bit; otherwise only one. Both carry boundaries are zero. Equivalently Ω_M(2e)=3 Ω_(M−1)(e) and Ω_M(2e+1)=Ω_(M−1)(e)+Ω_(M−1)(e+1), with out-of-range Ω set to zero. In particular Ω_M(0)=3^M; Ω_M(1)=(3^M−1)/2 is the unique maximum over positive e. For e≥2 the unique next maximum within the range is at 2, bounded by (3^M−3)/2. These facts follow by induction: a positive even argument scales by three, while an odd argument ≥3 is a sum of two nonzero-argument terms at the lower scale. When M=1 only the bound on e≥2 is relevant. This also gives the displayed power-of-two special case.

## Distances one, three, and beyond

At distance one the two-switch tape is literally the first difference of the one-switch tape. Shift the row range by one: the row lost costs one, the new row at depth T has two isolated edges and costs two. This gives H_m+1 exactly.

For odd distance d=2e+1≥3, the two dilated stencils at even row 2u occupy opposite parities and have no duplicate edge. Their cover costs at least one stencil's weight. At odd row 2u+1 their paired supports intersect in counts I_u(e)+I_u(e+1), where I_u(v) is the overlap for that row's undilated stencil at distance v: odd and even intersections correspond to the two shifts separately. The cover is at least half the total weight. Summing gives at least 3·3^M−Ω_M(e)−Ω_M(e+1), M=m−1, and there is one more unit at row zero because the two initial edges are disconnected rather than an adjacent pair. Since e≥1, the two overlap terms are at most the two largest distinct nonzero-distance overlap values. For M≥1 their sum is at most 3^M−2, proving the H_m+3 lower bound and isolating d=2 as the second minimum. At m=1 all spacings d≥2 cost four.

## More pulses: keep the coupled carries

For r same-parity switch locations divide their spacings by two; a common translate is irrelevant. For each nonempty subset of s pulses, the cardinality of their common translated Pascal mask contributes with coefficient (−2)^(s−1), by the expansion of the XOR indicator (1−product(1−2x_i))/2. To sum this intersection across rows, anchor at the rightmost shift in the chosen subset and write its common site as that shift plus x. The s offsets to test are x plus nonnegative fixed distances from the anchor. Jointly add these offsets, retaining their s carry bits. At each position there are two common x-bit choices, and the row-index bit has two choices if all resulting digits are zero, otherwise one. Start and finish with zero carries, excluding overflow. This uses O(m s 2^s) state operations for the subset. The total over subsets is O(m r 3^r), with integers of bit length polynomial in m and r. Multiply the final count by two to account for paired rows. Exact overlap can yield large savings, even though the disjoint-cover bound is attained far apart.

Example: at T=64 the costs for spacing 1,2,3,4 are 487,488,651,492. Thus larger spacing need not mean higher cost; powers of two place switches in the same derivative rather than mixing unrelated rails.

Finite replay checks 734 two- or four-pulse same-parity configurations against literal row-by-row vertex covers. The exact formulas concern a certified cap-three computation and its parity switches, not the infinite prime-2 wall.

## Exact spacing three, not just a lower bound

For m≥2 the cost at d=3 is **8·3^(m−2)+3**. To see this, let f be the Pascal mask of u and g=Df that of u+1. At even layer 2u, read the mixed-parity edge tape as two-slot blocks (f_i,f_(i−1)). A length-L run contributes L+1 to the cover (two singleton ends and an even middle run), except that consecutive runs separated by one zero save one by joining their adjacent ends. Thus this row costs w(f)+r(f)−gap1(f). At odd layer the blocks are (g_i+g_(i−1),g_i). A run of length L contributes L when L≥2 and two when L=1; different runs do not interact. This row costs w(g)+single(g).

Over u<2^M with M=m−1≥1, the respective totals for w, r, gap1, single are 3^M, (3^M+1)/2, 3^(M−1)−(3^(M−1)+1)/2, and 3^(M−1). For even u the mask is a dilation, producing singleton runs and one singleton gap per successive occupied pair in the undilated mask; odd u expands occupied runs by two. This gives all four statistics by induction. Shifting u to u+1 increases both the weight total and singleton-run total by one. Consequently the even-layer subtotal is 4·3^(M−1)+1 and the odd-layer subtotal is 4·3^(M−1)+2. The row identities also explain why dyadic separation four is cheaper than separation three at horizon 64, despite involving the greater distance.

[Standalone replay](https://github.com/eliottcassidy2000/math/blob/2aeb166f0501d2c097d1baee0bf6949360b9c3af/04-computation/gilbreath-nearby-switch-carry-cover.js) checks the digital overlap and the two odd spacings by literal covers.
