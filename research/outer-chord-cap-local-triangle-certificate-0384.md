# A larger three-shore packing in the full circular-cap tournament

In the [full chord-cap tournament](./outer-chord-full-cap-small-spectrum-and-factorial-growth.md), take vertex intervals scaled by R:
    
    I=[177,305]/1000, J=[567,695]/1000, K=[824,952]/1000.

Then I→J→K→I. The maximum I+J is exactly 1, hence that edge stays forward even at the boundary. The minimum I+K is 1001/1000 and the maximum I²+K² is 999329/1000000, hence every such edge reverses. The minimum J²+K² is 1000513/1000000, hence those edges remain forward. Each interval contains at least floor(128R/1000) integer vertices, and the three are disjoint.

Write k=floor(128R/1000), and take k vertices from each shore. Cyclically alternating the shores gives at least 3(k!)³ different directed spanning paths on these 3k vertices. Each extends to the full tournament by successive vertex insertion; restriction to the selected vertices recovers the original path, so extensions of different paths cannot coincide. Consequently

    log H(T_R) ≥ (48/125) R log R − O(R).

This improves the explicit 3/10 coefficient for this counting construction. It is still a lower bound, not a limiting growth coefficient or a statement about the Chan–Pak spectrum. As a reusable certificate, only three flat intervals and three endpoint comparisons are needed; the exact Gauss cap size is irrelevant.
