# The physical two-level seam formula holds at every population ratio

Write m for the number of layers of a frozen full seam, d for its doubled diagonals, and e(i,j) for the off-diagonal red count between layers i and j minus 2. The physically attainable red minimum is m²+d+E, where E minimizes the sum of e. The weighted one-per-type sampler can underprice this minimum. The two-level exceptions are not failures of the physical formula:

**For every six-type population vector with all entries in {u,v}, with positive integers u≤v, the exact physical minimum is the same six-schedule formula, at all ratios v/u.** This closes the physical side of the [two-level sampling envelope](https://github.com/eliottcassidy2000/math/blob/1da7e433e4f601bd534d082e75415b18b5038305/05-knowledge/results/shannon_erdos151_full_seam_exact_corner_sampling_envelope_20261212.md). Some sampling branches still genuinely underprice it.

More generally, suppose each singleton word occurs at least k times and each doubled word occurs at least l times, with k,l positive. Then every legal coloring satisfies

    E ≥ k² + kl.

If all three singleton populations are exactly k, this is sharp for *arbitrary* doubled populations with minimum l. It is also sharp when two singleton types of size k pair with the double type of size l. In these sharp cases a physical optimum cannot contain a negative pair e(i,j)=-1.

## Cut out the negative pairs, then sample the remainder

A two-layer window has e≥−1, with negativity possible only between two different doubled types. A three-layer window has nonnegative total pair excess. These are the exact small-window facts in [the full seam analysis](https://github.com/eliottcassidy2000/math/blob/b7ff4fcc4520e1fb3c1ac5f28459bbeca0dee2af/05-knowledge/results/hadamard_erdos151_full_seam_all_double_types_two_single_types_20261212.md). Here is their useful interaction with the [separately balanced theorem](https://github.com/eliottcassidy2000/math/blob/e3e499b6c5ba1289aa5ff5d0ee77fe00ad5c35c5/05-knowledge/results/euler_erdos151_separately_balanced_six_type_seam_20261212.md).

Choose a maximal matching of negative pairs, stopping once l pairs have been chosen. Let r≤l be the number removed. On a board of size m′, deleting a negative uv costs at least m′−3 excess: its own e is −1, and every other layer w has e(uw)+e(vw)≥1. Hence deleting r disjoint negative pairs costs at least r(m−r−2). No singleton layers were deleted, and each double type lost at most r layers.

* If r<l the remainder has **no negative pairs**. Restrict it to k per singleton type and l−r per doubled type. Since every pair excess in the remainder is nonnegative, discarding more layers cannot increase excess. The balanced theorem gives at least k²+k(l−r).
* If r=l, the unchanged singleton subboard contributes at least k². The total surplus outside it is nonnegative: with at least three doubles average their three-layer windows; with exactly two doubles and a negative pair, one singleton's window absorbs that pair. Mixed singleton–double pairs themselves are nonnegative.

In either case the full excess is at least

    k² + kl + r(m−k−r−2).

Because m≥3k+3l, the final term is strictly positive as soon as r>0. When r=0 the same balanced restriction gives the floor directly. This argument requires neither a large-ratio limit nor a case search in the full population space.

## Exactness and the sampler gap

If a singleton pair of populations k,k has its corresponding doubled type at population l, choose that pair as the charged pair in the [completion schedule](https://github.com/eliottcassidy2000/math/blob/b7ff4fcc4520e1fb3c1ac5f28459bbeca0dee2af/05-knowledge/results/hadamard_erdos151_full_seam_all_double_types_two_single_types_20261212.md). It attains k²+kl even if the other two doubled populations are much larger. All remaining two-level rays were already settled by equality with the exact sampler. Its exceptional rays have every singleton at u and at least one double at u, so the theorem gives the physical minimum m²+d+2u² there as well.

Thus the physical–sample gap on a two-level ray is now exact. It is max(0, v²−4uv+u²) when exactly two doubled types are heavy and no singleton is heavy; it is max(0, 2uv−8u²) when exactly one doubled type is heavy and no singleton is heavy; it is zero elsewhere. The two thresholds 2+√3 and 4 are thresholds for one-representative sampling, not for the actual combinatorial minimum. The whole six-dimensional physical population range is not classified by this floor.

## An exact region with arbitrarily many population levels

There is also a general lower bound that retains which types are small. Name the singleton populations a≤b≤c and the corresponding doubles d_ab,d_ac,d_bc. Put

    U = min(ab+d_ab·min(a,b), ac+d_ac·min(a,c), bc+d_bc·min(b,c)),
    L = ab+ac.

Then every physical excess is at least min(U,L), and the usual schedule gives at most U. In particular **the physical formula is exact whenever U≤ab+ac**, including every board with d_ab≤c. The six populations need not be two-level; the larger double populations have no upper bound.

To prove the lower bound, first assume there are no negative pairs. Sample one representative of each nonempty type and weight pair excess by the product of the populations. All charges omitted by sampling (same-type charges) are nonnegative. Three unlike singleton representatives force at least one charged pair. If at least two singleton pairs are charged, they cost at least L. Otherwise call the charged pair X,Y, of sizes x,y, and the third singleton Z of size z. If the double D containing X,Y is absent, its pair price is xy and we are done. If it is present, the exact [four-layer window](https://github.com/eliottcassidy2000/math/blob/d346a234bc83bc7de173dd629836b99f43d935e6/05-knowledge/results/hadamard_erdos151_full_seam_one_double_type_exact_20261212.md) gives the alternatives:

* A charge on XD or YD gives price at least xy+d_XY min(x,y).
* Otherwise e(X,Y)=3 and e(Z,D)=2. If 2z≥min(x,y), their price 3xy+2z d_XY is at least the same pair price. If 2z<min(x,y), the two cheapest singleton products are xz,yz, and xz+yz≤xy≤3xy. The price is at least L.

Either way every sample pays at least min(U,L). To handle negatives remove one negative pair at a time. Each deletion costs at least m′−3 in excess on the current m′-layer board. It reduces only two different doubled populations by one; hence it reduces U, and therefore min(U,L), by at most b, since each of the three candidate prices contains only one doubled population. Here m′−3>b because there are at least a+b+c singleton layers and the two removed doubles. Undoing the deletions proves the claim and shows that equality in this region precludes a negative pair.
