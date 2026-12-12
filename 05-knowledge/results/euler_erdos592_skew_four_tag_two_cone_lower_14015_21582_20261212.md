# A skewed four-tag bank gives 14015/21582 on the actual Darby two-cone patch

This improves [Gauss's 2587/3987](https://github.com/eliottcassidy2000/math/commit/0c01f39463591de77204ccf8b86dce050dd49170) on the same [actual role-swap star](https://github.com/eliottcassidy2000/math/commit/cab6bef115d3be713f236de2e5d591246b8f83bf). It is a constructive lower bound for those two cones, not full-Darby capacity.

In the outer cone mix balanced three tags with probability p=267/9592 and the ordered four masses (13/30,7/30,1/6,1/6) otherwise. This splits the first two masses of Gauss's four-tag component unequally in a direction that preserves their sum. For an ordered mass vector w, ordinary omission is e₂(w), simultaneous two-spoke omission is e₃(w), and the rate at cumulative pivot mass u_j has mass w_j(1−u_j+w_j). The remaining rate mass is e₂(w), at zero. The two outer components therefore give these exact summaries:

    component         spoke S    allowed link L    E g_3(old star rate)
    balanced three    2/3        17/27             25/81
    skew four         146/225    13/20             202/675

On the skew component the nonzero rate/mass table is (13/30,13/30), (2/3,119/900), (5/6,1/18), (1,1/36). The mixture has
```
r=S=14015/21582, L=20387/31392, d=L−r=17/345312,
G=E g_3=2873/9592, q=1−r=7567/21582.
```
Use inner balanced-three probability p_in=24r−15=2105/3597, otherwise balanced four. This sets ordinary spoke probability r, with ordinary inner link probability 253921/388476≥r.

Move mass 4d from outer rate zero to rate 1/4, using the same uniform per star edge to ensure every retained inner shared edge is an allowed outer edge. The new star retention is r and g_3 increases by d. Assign the inner four-tag quota first to the still-zero and moved 1/4 atoms; their combined mass is q. The shortfall 1385/21582 fits inside the 13/30 atom, whose total mass is 24245/57552. The rate 13/30 has g_3−g_4=1/80 (rather than the 1/48 paid at 1/3 in the earlier construction). The mixed-link retention is exactly

    q+G+d−(1385/21582)/80 = r.

All allocations are nonnegative, with 4d<q. Filling the largest tail contact levels and merging only the already shared star bits works as in the cited construction. Every named triangle belongs to one of the two cones. The lower bound exceeds 2587/3987 by 1673/3186942.

For reusing the method, if the least-cost nonzero atom used for a quota shortfall costs λ and remains large enough, the active equality is linear in the mixing weight: with S=r, the mixed-link gate is (3−23λ)r ≤ 1+G+L−15λ. This is useful for searching ordered mass vectors without carrying a numerical optimizer into the proof. Here λ=1/80 and the rational witness checks the active branch exactly. No extremality over all ordered palettes is claimed.
