# A position-by-position obstruction for all-subset winner triangles

[Euclid's tagged actual-prime patches](https://github.com/eliottcassidy2000/abstract-structures/commit/e9510ef7a04afadcadca306b384ef0eec304f2b8) separate a readable local patch from control of which members of an ordered candidate pool survive. The same note obtained an O(m log m) threshold after which a pool cannot force the same mixed winner triangle on every m-subset. The threshold can be made essentially the subset size:

    P ≥ max(m+1, m−1+ceil(log₂(m−1)))       (m≥3).

Here P is the size of a pool of strictly increasing real inputs, and the output marks say which parent wins at every absolute-gap comparison, with ties a third mark. Under this hypothesis, if every m-subset gives the same marked triangle, the common triangle is entirely right-wins or entirely left-wins. This is a sufficient threshold, not an assertion that it is optimal.

## 1. Overlapping placements force one first-row direction

The first comparison row has m−2 cells, each comparing gaps across a source triple. In a consecutive run of m+1 pool entries, choose any triple that can occupy either of two consecutive comparison positions in an m-subset by deleting one entry before or after it. Explicitly for positions i,i+1 with 0≤i≤m−4, take pool entries with local indices i+1,i+2,i+3 and delete before or after. The same triple then forces equality of the two common labels. Hence every comparison in the common first row has one label.

Every consecutive pool triple is feasible as a consecutive triple in some m-subset; so is any triple spanning at most P−m+3 pool entries, since one can fill from outside its span. The common label cannot be tie: consecutive triples would force all adjacent pool gaps equal, and a triple that skips one entry in a four-entry span then gives unequal gaps. Reverse and negate the ordered list if necessary, taking the common label to be right. In particular the original pool gaps are strictly increasing.

## 2. Witness each prescribed cell in a separate subset

Put s=ceil(log₂(m−1)), so P≥m+s−1. A run p_(j−1),p_j,…,p_(j+s) of length s+2 fits in the span window P−m+3. Every triple anchored at p_(j−1) and using consecutive later entries in this run therefore wins right. Iterating their inequalities gives

    p_(j+s)−p_j > (2^s−1)(p_j−p_(j−1)).

For a single target cell, let k be its parent depth counted from the first gap row, and i its left source index in the m-subset. The target uses k+3 source entries, so 0≤k≤m−3 and j=i+k+1. Choose the first j+1 subset entries as consecutive pool entries p_0,…,p_j, then take p_(j+s), and complete from consecutive entries to its right. This needs exactly m+s−1 pool entries. All prior gaps in this subset are bounded by B=p_j−p_(j−1) because the original pool gaps increase. The new large terminal gap is M>(2^s−1)B≥(k+1)B.

Every comparison whose cone lies wholly among the earlier gaps stays in [0,B], by the maximum principle for nonnegative absolute differences. Along the right edge ending in M, each of the k successive folds subtracts an earlier contribution between zero and B: inductively its right parent remains >B and is larger. The target's right parent is thus at least M−kB>B, while the left parent is ≤B. This particular subset witnesses a right win at the target. Since the mask is assumed common, all targets must win right.

This changes the forcing argument: we do not need a single deliberately thinned subset that gives right wins everywhere. We only need enough free slots to force **one named comparison at a time**, and the universal hypothesis then glues those witnesses into the common mask.

## Scope

The argument is purely about real ordered pools and a universal-subset assumption. Euclid's separate tag construction still reads mixed winners that do occur. This threshold supplies neither an occurrence theorem for a prescribed mixed prime patch nor any control at the anchored prime-3 wall.
