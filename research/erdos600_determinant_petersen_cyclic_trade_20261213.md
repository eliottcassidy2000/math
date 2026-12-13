# The cyclic orientation survives a one-edge gain in each patch

Use the [determinant packing proof](https://github.com/eliottcassidy2000/math/commit/0d97a60adb241be1d6608295604bb7594def86b4) and its vertex order. Delete 0:1, 0:2, 1:2; insert 0:4, 0:7, 1:3, 2:11. Orient all 46 resulting edges upward by default except the following edges, which point downward:

0:4, 0:6, 0:9, 1:3, 1:8, 1:14, 2:4, 2:7, 2:11, 3:5, 3:11, 4:10, 4:12, 5:9, 6:7, 6:14, 7:8, 7:13, 8:11, 9:11, 9:12, 11:13, 12:14.

This finite certificate came from two-color propagation of orientation parity along the triangle constraints. Every triangle is cyclic and each edge has one or two triangles. Transfer to any selection of the disjoint determinant patches. In the augmented baseline, all edges outside the interiors of selected patches belong to unique old triangles also exterior to those interiors. Orient each such triangle freely and independently. The triangle locality proof for the undirected packing ensures no crossing conflict is introduced by the repairs. Thus every gain 0 through M=(1−o(1))N/15 is possible even with a single orientation in which all triangles are cyclic, with no extremality claim. The unmarked 0–3 options are not presumed to preserve this mark.
