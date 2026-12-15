# Exact arc characterization for an odd-cycle distance-three bank

Take an odd cycle on g named factors, add any near-perfect matching of non-cycle pairs, and put a singleton report on the unmatched name u. The rank is 3gd and there are (3g+1)/2 distinct addresses. [Weil's corrected matching](https://github.com/eliottcassidy2000/math/commit/4b16db7f71274512ffd3730a569445ae6d99be26) attains distance three in its range. Here is a criterion for *every* prescribed matching, including geometric restrictions on the allowed chords.

1. **Cover the cycle by odd arcs.** Each chord has one odd- and one even-length path between its endpoints on the base cycle. The union of the odd paths of the chords must cover every cycle edge.
2. **Test closed intervals away from the singleton.** For each nonempty proper interval of names not containing u, either some chord crosses its boundary or some chord internal to the interval has even separation measured along that interval.

These two conditions are together necessary and sufficient for distance at least three. They use only cyclic order and the prescribed matching, not a search over 3^g sign boards.

For a proper support, the cycle cut detects at least two reports. If the support is not one contiguous cycle interval, at least four are detected. An interval containing u gets its third detection from the singleton. On any other interval the only signing that can escape internal cycle detection alternates along that interval. An internal chord detects this alternating signing exactly at even separation along the interval; a crossing chord detects regardless. Conversely if neither chord condition holds the alternating interval signing yields exactly two. This also treats an interval of length g−1.

For full support the singleton detects. The number of same-sign cycle edges on an odd cycle is odd, so only the signing with one same-sign cycle edge e can have fewer than three reports. The signs along any path of length L flip on every edge except e if the path contains e. Its endpoints agree exactly when L minus the indicator of containing e is even. In particular a chord detects this signing exactly when e lies on the chord's odd path. Every possible e is attained by a signing. This proves the first condition and its necessity. All the signed supports used in the converse are realized by actual two-valued depth records, by exchanging the two depths on plus and minus coordinates.

The two constraints are independent. On a 5-cycle with unmatched 4 and chords 02,13, all proper intervals pass but the odd paths miss edge 12. On a 13-cycle with unmatched 12 and chords 02,14,35,69,(7,10),(8,11), the odd paths cover the entire cycle but interval 6 through 11 is closed and its three internal chords all have odd separation. Alternating only on that interval gives exactly two detections. Thus a full-support solution to the odd-cycle condition alone is not enough when pairs are constrained.

This is the normalized distinct-address, whole-read model for the native Project 04 comparison, not a new Lean build or a global arithmetic descent.
