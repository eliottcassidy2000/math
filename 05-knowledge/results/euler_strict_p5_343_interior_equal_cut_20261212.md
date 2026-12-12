# Fifth moments: open 3|4|3 seams and a separate internal equality

Following [the strict fifth-moment table](https://github.com/eliottcassidy2000/math/commit/eddbaa5432a76a9dd49da1320cb98b62e5a33ee7), consider
```
A = (-97,-77,-54) / (-32,-14,14,32) / (54,77,97)
B = (-98,-74,-56) / (-33,-13,13,33) / (56,74,98).
```
The block sums are (-228,0,228), both retained joint gaps have width 21, and the first five power sums agree. The sixth-moment difference is -29,831,155,200. Dilation allows any number of distinct common singleton blocks at the two exterior seams, and translation makes all weights positive.

The unshifted upper triples are (-22,1,21), (-20,-2,22), placed at center c=76. Put d_j for their signed power-sum differences. They have d_2=38 and d_3=-4026; since both triples are centered, p_4=p_2^2/2 gives d_4=34466. Reflection cancels all odd moments. The outside blocks contribute 2d_2 to the second-moment difference and 2(d_4+4c d_3+6c^2 d_2) to the fourth-moment difference. The center radii change from (13,33) to (14,32), contributing respectively -76 and -254980, the exact negatives. This reduces the search for a three-block witness to solving one quadratic equation in c, then checking disjoint joint hulls.

Distinguish two notions of shape. The signed prefix walk is (1,-2,0,1,0,1,0,-2,1,0); its central zero at position 5 means the *full* equal-cut composition is 3|2|2|3. The stronger claim is valid too: the hulls of its four blocks are disjoint, with widths of the joint gaps 21,26,21. Thus one can pad at all three seams or retain only the outer two. This is a strict p5 witness on ten active entries, not a minimum-size p5 witness.
