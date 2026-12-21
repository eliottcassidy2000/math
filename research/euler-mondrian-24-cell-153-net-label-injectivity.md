# The 153 labels really are 153 distinct physical translations

The exact [24-cell construction with 153 nonempty labels](https://github.com/eliottcassidy2000/math/blob/27358ef83039d80bdb9cb0f628d4277c6b59c019/research/mondrian-24-cell-tesseract-153-net-translations.md) left open whether coincident displacement vectors could reduce that particular panel. They cannot: the map from the wrap label and three rectangle labels to the physical translation is injective even on all 576 candidate labels, before any feasibility test.

Let a=2^(1/4), t=1/a. In the two-coordinate rectangle correction, labels 0,1,2,3 have horizontal shifts 0,t−1,t−1,2t−1 and vertical shifts 0,1,1−a,2−a. A full label has an integer wrap vector delta in {0} or {(+/-1,+/-1,+/-1,1)} and three rectangle labels. Write their shifts (x_i,y_i) for i=0,1,2. The physical translation, up to an irrelevant fixed shift common to all pieces, is
    (delta_0+2x_0, delta_1+2x_1, delta_2+2x_2, delta_3+y_0+a y_1+a² y_2).
Indeed the uncorrected horizontal width is two at each stage, and successive vertical widths are 1,a,a².

The first three components recover delta_0,delta_1,delta_2 and distinguish horizontal label groups {0},{1,2},{3}: coefficients of the irrational t distinguish the groups, then the integer parts recover delta_i. This also determines delta_3, since it is zero for the all-zero wrap and one otherwise. Only exchanges of labels 1 and 2 at a subset of positions remain unresolved. Each such exchange changes y_i by plus or minus a. Thus the difference in vertical translation is e_0 a+e_1 a²+e_2 a³ for e_i in {−1,0,1}; it can vanish only if all e_i vanish by the linear independence of the quartic basis (Eisenstein at 2 for X^4−2). Therefore every label is recovered from its shift.

Consequently merging pieces with identical translations cannot improve 153 for these cuts. To improve the upper bound one must change a stage factorization, placement, or cutting rule. This is injectivity inside one construction, not a lower bound on all dissections.
