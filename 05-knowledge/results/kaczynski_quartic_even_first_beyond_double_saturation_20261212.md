# One edit beyond double saturation in even order

Extend [the exact profile at s=2h](https://github.com/eliottcassidy2000/math/commit/39be36eed2ed1fbc16409acf40b3dd3df5387cb7) to the first larger edit radius. Let n=2h+2, h≥400, and require minimum support size s=2h+1 modulo cuts and global reversal. Then the exact minimum quartic sign distance is

    2(2h+1)(h²−3)+2.

Equality holds precisely for two disjoint saturated h-edge stars with one extra edge joining two leaves on either one of the stars. No more than the even branch at this next radius is claimed.

## 1. Minimality and the target

A support of s edges in this range is minimum if and only if its maximum degree is at most h. Singletons give necessity. A size-two cut has size 4h and contains at most 2h support edges by degree summation. All cuts with both sides of size at least three, and all complemented cuts other than trivial equivalences, have at least 2s entries (the minimum complemented-cut size is h(h+1)). These bounds give sufficiency, including simultaneous switching of two hubs.

Use the [exact hub ledger](https://github.com/eliottcassidy2000/math/commit/4c9d7ab7fbf043ce0711d1f72f138e6289353d0f) and the [fractional edge-assignment bound](https://github.com/eliottcassidy2000/math/commit/ad74b8b52f69a6162ea33dacfbd25424b92b7c0a). The standard base B=s(n−3)(n−s−1) is zero at this radius. Normalize distances by 2(n−1). The proposed normalized result is h²−3+1/(2h+1), or (h+1)(h−2) plus the residual target h−1+1/(2h+1).

## 2. Both hubs must be saturated

Write D for the largest degree. If D≤2h/3, the fractional estimate at s=2h+1 gives U≥s((s+1−D)/2−sqrt(s/2))>h²+3h, for h≥400. For example sqrt(h+1/2)≤h/18. The sparse ledger contributes at least (1−2/h)U in normalized units, already strictly above the target.

If 2h/3<D<h put x=h−D and let H be the residual after deleting the first hub, of size r=h+1+x. The actual degree hub term r(D−2) is short of (h+1)(h−2) by x(x+3). If the largest residual degree E≤h/2, the fractional estimate gives U_H≥h²/5: use r≥h and sqrt(r/2)≤h/20 for h≥400. After multiplication by 1−2/h this exceeds x(x+3)+h. If E is between h/2 and D, use the concave lower bound U_H≥(r−E)(E−2). At h/2 it is at least h²/4−h, enough for the same inequality. At E=D it is (2x+1)(D−2); after multiplication by 1−2/h and subtraction of x(x+3), it is strictly greater than

    (2x+1)(2h/3−4)−x(x+3) ≥ (h−11)x+2h/3−4 > h.

The middle inequality uses x≤h/3, and the last uses x≥1. Thus an unsaturated first hub cannot tie.

Now D=h, r=h+1. Strip off the first hub term and consider the residual H. If E≤h/2 the fractional estimate again gives U_H≥h²/5. For h/2≤E≤h−1, the concave lower bound has endpoints at least h²/4−h and 2(h−3). Both, after multiplication by 1−2/h, exceed h. This is more than the entire allowed residual target. Thus E=h as well. The two hubs are nonadjacent in the original graph, since otherwise the second had degree h+1. Their star edges are all but one edge of the support, and the remaining edge cannot meet either hub.

## 3. The overlap formula settles equality

Call the first and second sets of h leaves A and C, let k=|A∩C|, and let e be the extra edge. Within the residual, the contribution beyond its own h-star base is 0, 6, or 4 according as e is inside, crosses, or is exterior to C, **plus** the nonnegative fourfold path-end term of the hub ledger. Relative to the first hub, the second star alone pays 4h+2k in the crossing/exterior terms. Its length-two paths already contribute at least 4k(h−k) through the marked endpoint term relative to A. Thus k≥3 is too expensive by the crossing term alone, and k=1 or 2 is too expensive because of the mixed paths (h≥400). Necessarily k=0 at equality.

For k=0 the two leaf sets partition the remaining vertices. If e stays within one leaf set it pays 4 relative to the other hub and 0 relative to its own, with no mixed path contribution. If e crosses between the two sets it pays at least 12, so cannot tie. Hence the total increment over the two base terms is 4(h+1), with exactly the stated equality cases. Adding the three terms gives

    2(n−1)(h+1)(h−2) + 2(n−1)(h−2) + 4(h+1)
      = 2(2h+1)(h²−3)+2.

All exhibited supports are minimum by Section 1.

## Three different uses of marking a hub

- [Double-star spectral seam](https://github.com/eliottcassidy2000/math/commit/98dd57643956b7f599967c4aa50ca4650efc00dc): cutting the contact between hubs separates a product from a correction. In this count the correction is measured by crossing edges and mixed length-two paths.
- [Two-prime star-forest density](https://github.com/eliottcassidy2000/math/commit/8c5251cd68a7b0f1e88903f780612c6c4c5a46b1): count per shared residue before averaging over stars. Here the same idea is to charge each residual edge in its actual marked A/C placement, not only by the residual score.
- [Higher-dimensional directions glued at one common anchor](https://github.com/eliottcassidy2000/math/commit/a6d2b5c65762f28c181dbca1bcbd7a69486e3b9e): tiny seam data can distinguish otherwise equal arms. Here an overlap of one or two leaves supplies a linearly large correction even though neither hub degree changes.
