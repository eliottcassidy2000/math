# The exact two-append veto compresses every constant run

The [height-capped exact two-append test](https://github.com/eliottcassidy2000/math/blob/26ab7e52dbdbbfc57c71e5d7be5cf5c3f4f81e5d/research/gilbreath-leading-two-append-exact-height-capped-dynamic-test.md) costs O(LH) for an edge of length L when testing drivers of height at most H. If the edge is given as R constant runs, it instead costs **O(RH)**, without expanding any run. Positive equal drivers compress as well as zeros. In addition, only strict right-to-left record heights among the tested drivers need inspection. This computes the exact veto, not a bound based on independent tiles.

## Why most gates can be omitted

With suffix orbit mass F_i(x) and clipped minima M_i=min(H,min_(x≥0)F_i(x)), the recurrence F_i(x)=x+F_(i+1)(|x−a_i|) implies M_i≥M_(i+1). A gate at i is safe precisely when a_i≤1+M_(i+2), under the same old hole-free premise as the original test. If a later eligible driver has height at least a_i, its test is at least as hard, since its suffix is shorter. It therefore suffices to check the strict suffix records. Each eligible constant run contributes at most one such gate, at its last occurrence, and height 0 never contributes. The terminal gate is automatic under the hole-free premise. If desired, the physical positive-gap convention's relaxed first gate can be handled separately rather than eliminating a later gate in its favor.

## Batch an entire run in one pass over the height states

A block of m drivers equal to d maps an entering x to y and contributes mass C before its terminal y is counted. For d=0, C=mx and y=x. For d>0 let

    p=min(m,floor(x/d)),  r=m−p,  v=x−pd.
    C=px−dp(p−1)/2 + floor(r/2)d + (r mod 2)v,
    y=v if r is even, and d−v otherwise.

The first p steps subtract d; the remaining steps alternate v and d−v. If p=m there are no alternating steps and this formula still applies even if v≥d. Thus the clipped suffix-state vector updates via x↦min(H,C+F(y)) in O(H) operations per run segment. As before assign clipped mass H to y>H. This is exact even when d>H: if an above-cap state is reached strictly inside the segment, C itself includes it, so no unsafe orbit is discarded.

Split runs only at suffix indices i+2 needed by the surviving gates and sweep backward. There are at most R additional segments. Test the required minimum and remember its minimizing entry when a gate fails. The original positive-branch inversion recovers a literal bad first half-gap by adding the prefix sum through i+1, which is available from run lengths. Working storage is O(H+R), or two length-H vectors plus a streaming list of splits and gates. On an uncompressed input, reading the runs costs a further O(L).

The run formula and the suffix-record test were independently checked against all first appends on the same 10,717 hole-free edges with lengths at most 7 and drivers at most 4. This uses the fold itself; the [weighted tile method](https://github.com/eliottcassidy2000/math/blob/4ff75e369d8111208db5fca19c8a3fe4f15b45f3/research/gilbreath-weighted-fold-tiles-after-zero-contraction.md) instead trades exactness for height-independent fixed-size tiles, which can still be preferable on an edge without long repeats. Neither method bounds the actual next gap or proves indefinite renewal.
